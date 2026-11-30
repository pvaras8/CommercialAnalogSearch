"""Persistent FPSim2 index and provider metadata store."""

import json
import logging
import os
import shutil
import sqlite3
import time
import uuid
from contextlib import contextmanager
from datetime import UTC, datetime
from hashlib import sha256
from pathlib import Path

from FPSim2 import __version__ as fpsim2_version
from FPSim2.io import create_db_file
from rdkit import __version__ as rdkit_version

from .config import FingerprintConfig
from .providers.registry import get

LOG = logging.getLogger(__name__)
MANIFEST_NAME = "integrity.json"
COPY_BUFFER_SIZE = 16 * 1024 * 1024


class IndexInfrastructureError(RuntimeError):
    """Raised when an index cannot be staged or published safely."""


def index_paths(
    root: Path, provider: str, fingerprint: FingerprintConfig | None = None
) -> tuple[Path, Path, Path]:
    """Return paths while preserving the original default-Morgan layout."""
    legacy_morgan = fingerprint is None or (
        fingerprint.kind == "morgan" and fingerprint.radius == 2 and fingerprint.n_bits == 2048
    )
    if legacy_morgan:
        folder = root / provider
    else:
        folder = root / provider / "indexes" / fingerprint.slug
    return folder / "fingerprints.h5", folder / "catalog.sqlite", folder / "metadata.json"


def _compatible(
    metadata: dict,
    catalog_version: str,
    fingerprint: FingerprintConfig,
    limit: int | None,
) -> bool:
    return (
        metadata.get("catalog_version") == catalog_version
        and metadata.get("fingerprint") == fingerprint.as_dict()
        and metadata.get("record_limit") == limit
    )


def manifest_path(paths: tuple[Path, Path, Path]) -> Path:
    return paths[2].parent / MANIFEST_NAME


def _sha256_file(path: Path) -> str:
    digest = sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(COPY_BUFFER_SIZE):
            digest.update(chunk)
    return digest.hexdigest()


def _manifest_for(paths: tuple[Path, Path, Path], metadata: dict) -> dict:
    return {
        "manifest_schema_version": 1,
        "created_at": datetime.now(UTC).isoformat(),
        "identity": {
            key: metadata.get(key)
            for key in ("provider", "catalog_version", "record_count", "indexed_at", "fingerprint")
        },
        "files": {
            path.name: {"size": path.stat().st_size, "sha256": _sha256_file(path)} for path in paths
        },
    }


def _read_json(path: Path, label: str) -> dict:
    try:
        value = json.loads(path.read_text())
    except (OSError, json.JSONDecodeError) as exc:
        raise IndexInfrastructureError(f"Cannot read {label} {path}: {exc}") from exc
    if not isinstance(value, dict):
        raise IndexInfrastructureError(f"Invalid {label} at {path}")
    return value


def _check_manifest_sizes(paths: tuple[Path, Path, Path], manifest: dict) -> None:
    files = manifest.get("files", {})
    for path in paths:
        expected = files.get(path.name)
        if not expected or not path.is_file():
            raise IndexInfrastructureError(f"Missing indexed file or manifest entry: {path}")
        if path.stat().st_size != expected.get("size"):
            raise IndexInfrastructureError(f"Size mismatch for {path}")


def _check_manifest_hashes(paths: tuple[Path, Path, Path], manifest: dict) -> None:
    _check_manifest_sizes(paths, manifest)
    for path in paths:
        if _sha256_file(path) != manifest["files"][path.name].get("sha256"):
            raise IndexInfrastructureError(f"SHA-256 mismatch for {path}")


def _check_space(destination: Path, required: int) -> None:
    destination.mkdir(parents=True, exist_ok=True)
    free = shutil.disk_usage(destination).free
    reserve = max(256 * 1024 * 1024, required // 20)
    if free < required + reserve:
        raise IndexInfrastructureError(
            f"Insufficient space in {destination}: need {required + reserve:,} bytes, "
            f"have {free:,} bytes"
        )


@contextmanager
def _index_lock(folder: Path, purpose: str, timeout: float = 600.0):
    """Coordinate copies using atomic directory creation, including on NFS."""
    folder.mkdir(parents=True, exist_ok=True)
    lock = folder / f".{purpose}.lock"
    deadline = time.monotonic() + timeout
    while True:
        try:
            lock.mkdir()
            (lock / "owner.json").write_text(
                json.dumps(
                    {
                        "pid": os.getpid(),
                        "host": os.uname().nodename,
                        "started": datetime.now(UTC).isoformat(),
                    }
                )
            )
            break
        except FileExistsError:
            if time.monotonic() >= deadline:
                raise IndexInfrastructureError(
                    f"Timed out waiting for concurrent index operation: {lock}. "
                    "Inspect the owner file before removing a stale lock."
                )
            time.sleep(1.0)
    try:
        yield
    finally:
        owner = lock / "owner.json"
        if owner.exists():
            owner.unlink()
        lock.rmdir()


def validate_index(
    paths: tuple[Path, Path, Path], fingerprint: FingerprintConfig | None = None
) -> dict:
    """Validate HDF5 readability, SQLite row count and metadata consistency."""
    from FPSim2 import FPSim2Engine

    fp_path, db_path, meta_path = paths
    if not all(path.is_file() and path.stat().st_size > 0 for path in paths):
        raise ValueError(f"Incomplete index at {fp_path.parent}")
    metadata = json.loads(meta_path.read_text())
    if fingerprint is not None and metadata.get("fingerprint") != fingerprint.as_dict():
        raise ValueError("Fingerprint metadata does not match the requested representation")
    engine = FPSim2Engine(str(fp_path), in_memory_fps=False)
    if fingerprint is not None and (
        engine.fp_type != fingerprint.fpsim2_type or engine.fp_params != fingerprint.fpsim2_params
    ):
        raise ValueError("FPSim2 embedded fingerprint parameters do not match metadata")
    connection = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    try:
        count = int(connection.execute("SELECT COUNT(*) FROM compounds").fetchone()[0])
    finally:
        connection.close()
    if count != metadata.get("record_count"):
        raise ValueError(
            f"SQLite count {count} differs from metadata {metadata.get('record_count')}"
        )
    return metadata


def _copy_and_hash(source: Path, destination: Path) -> tuple[int, str]:
    digest = sha256()
    size = 0
    with source.open("rb") as reader, destination.open("xb") as writer:
        while chunk := reader.read(COPY_BUFFER_SIZE):
            writer.write(chunk)
            digest.update(chunk)
            size += len(chunk)
        writer.flush()
        os.fsync(writer.fileno())
    shutil.copystat(source, destination)
    return size, digest.hexdigest()


def _publish_index(
    source: tuple[Path, Path, Path],
    destination: tuple[Path, Path, Path],
    manifest: dict,
) -> None:
    """Publish closed files to persistent storage; never open HDF5/SQLite there."""
    folder = destination[0].parent
    required = sum(path.stat().st_size for path in source)
    _check_space(folder, required)
    with _index_lock(folder, "publish"):
        if any(path.exists() for path in destination):
            if all(path.exists() for path in destination) and manifest_path(destination).exists():
                existing = _read_json(manifest_path(destination), "integrity manifest")
                _check_manifest_sizes(destination, existing)
                if existing.get("identity") == manifest.get("identity"):
                    LOG.info("Compatible persistent index already published at %s", folder)
                    return
            raise IndexInfrastructureError(
                f"Refusing to overwrite existing index at {folder}; recover it or use a new root"
            )
        token = uuid.uuid4().hex
        staged = tuple(path.with_name(f".{path.name}.{token}.copying") for path in destination)
        staged_manifest = folder / f".{MANIFEST_NAME}.{token}.copying"
        try:
            copied: dict[str, dict[str, int | str]] = {}
            for source_path, staged_path in zip(source, staged, strict=True):
                size, digest = _copy_and_hash(source_path, staged_path)
                copied[source_path.name] = {"size": size, "sha256": digest}
            if copied != manifest["files"]:
                raise IndexInfrastructureError("Persistent copy checksum differs from local source")
            staged_manifest.write_text(json.dumps(manifest, indent=2) + "\n")
            for staged_path, destination_path in zip(staged, destination, strict=True):
                staged_path.replace(destination_path)
            staged_manifest.replace(manifest_path(destination))
        finally:
            for path in (*staged, staged_manifest):
                if path.exists():
                    path.unlink()


def _copy_persistent_to_local(
    persistent: tuple[Path, Path, Path],
    local: tuple[Path, Path, Path],
    manifest: dict | None,
) -> dict:
    """Copy with streaming hashes and atomically activate the local cache."""
    folder = local[0].parent
    required = sum(path.stat().st_size for path in persistent)
    _check_space(folder, required)
    with _index_lock(folder, "cache"):
        if manifest is not None and all(path.exists() for path in (*local, manifest_path(local))):
            local_manifest = _read_json(manifest_path(local), "local integrity manifest")
            try:
                _check_manifest_hashes(local, local_manifest)
            except IndexInfrastructureError:
                pass
            else:
                if local_manifest.get("identity") == manifest.get("identity"):
                    return local_manifest
        token = uuid.uuid4().hex
        staged = tuple(path.with_name(f".{path.name}.{token}.copying") for path in local)
        staged_manifest = folder / f".{MANIFEST_NAME}.{token}.copying"
        try:
            copied: dict[str, dict[str, int | str]] = {}
            for source_path, staged_path in zip(persistent, staged, strict=True):
                size, digest = _copy_and_hash(source_path, staged_path)
                copied[source_path.name] = {"size": size, "sha256": digest}
            if manifest is not None and copied != manifest.get("files"):
                raise IndexInfrastructureError(
                    "Local copy does not match persistent SHA-256 manifest"
                )
            metadata = _read_json(staged[2], "copied metadata")
            local_manifest = manifest or {
                "manifest_schema_version": 1,
                "created_at": datetime.now(UTC).isoformat(),
                "identity": {
                    key: metadata.get(key)
                    for key in (
                        "provider",
                        "catalog_version",
                        "record_count",
                        "indexed_at",
                        "fingerprint",
                    )
                },
                "files": copied,
            }
            staged_manifest.write_text(json.dumps(local_manifest, indent=2) + "\n")
            for staged_path, destination_path in zip(staged, local, strict=True):
                staged_path.replace(destination_path)
            staged_manifest.replace(manifest_path(local))
            return local_manifest
        finally:
            for path in (*staged, staged_manifest):
                if path.exists():
                    path.unlink()


def stage_index_for_search(
    persistent_root: Path,
    local_root: Path,
    provider: str,
    fingerprint: FingerprintConfig,
) -> tuple[Path, Path, Path]:
    """Reuse or refresh a validated node-local read cache."""
    persistent = index_paths(persistent_root, provider, fingerprint)
    if not all(path.is_file() for path in persistent):
        raise IndexInfrastructureError(f"Incomplete persistent index at {persistent[0].parent}")
    persistent_meta = _read_json(persistent[2], "persistent metadata")
    if persistent_meta.get("fingerprint") != fingerprint.as_dict():
        raise IndexInfrastructureError("Persistent fingerprint metadata is incompatible")
    persistent_manifest_path = manifest_path(persistent)
    persistent_manifest = (
        _read_json(persistent_manifest_path, "integrity manifest")
        if persistent_manifest_path.exists()
        else None
    )
    if persistent_manifest is not None:
        _check_manifest_sizes(persistent, persistent_manifest)
    local = index_paths(local_root, provider, fingerprint)
    if persistent_manifest is None:
        with _index_lock(persistent[0].parent, "recover"):
            if persistent_manifest_path.exists():
                persistent_manifest = _read_json(persistent_manifest_path, "integrity manifest")
                _check_manifest_sizes(persistent, persistent_manifest)
            else:
                LOG.info("Recovering manifestless index through node-local validation")
                local_manifest = _copy_persistent_to_local(persistent, local, None)
                validate_index(local, fingerprint)
                temporary = persistent_manifest_path.with_name(f".{MANIFEST_NAME}.copying")
                temporary.write_text(json.dumps(local_manifest, indent=2) + "\n")
                temporary.replace(persistent_manifest_path)
                LOG.info("Recovered legacy index manifest at %s", persistent_manifest_path)
                return local
    if persistent_manifest is not None and all(
        path.exists() for path in (*local, manifest_path(local))
    ):
        try:
            local_manifest = _read_json(manifest_path(local), "local integrity manifest")
            _check_manifest_hashes(local, local_manifest)
            local_meta = validate_index(local, fingerprint)
            if local_manifest.get("identity") == persistent_manifest.get(
                "identity"
            ) and local_meta.get("indexed_at") == persistent_meta.get("indexed_at"):
                LOG.info("Reusing compatible local index cache %s", local[0].parent)
                return local
        except (ValueError, OSError, IndexInfrastructureError):
            pass
    LOG.info("Copying index to node-local cache %s", local[0].parent)
    _copy_persistent_to_local(persistent, local, persistent_manifest)
    validate_index(local, fingerprint)
    return local


def recover_index(
    persistent_root: Path,
    local_root: Path,
    provider: str,
    fingerprint: FingerprintConfig,
) -> dict:
    """Recover a legacy manifest without rebuilding molecular fingerprints."""
    persistent = index_paths(persistent_root, provider, fingerprint)
    if not all(path.is_file() for path in persistent):
        raise IndexInfrastructureError(f"Incomplete persistent index at {persistent[0].parent}")
    metadata = _read_json(persistent[2], "persistent metadata")
    if metadata.get("fingerprint") != fingerprint.as_dict():
        raise IndexInfrastructureError("Persistent fingerprint metadata is incompatible")
    existing_manifest = manifest_path(persistent)
    if existing_manifest.exists():
        manifest = _read_json(existing_manifest, "integrity manifest")
        _check_manifest_sizes(persistent, manifest)
        stage_index_for_search(persistent_root, local_root, provider, fingerprint)
        return manifest

    local = index_paths(local_root, provider, fingerprint)
    if all(path.is_file() for path in local):
        try:
            local_metadata = validate_index(local, fingerprint)
            identity_keys = (
                "provider",
                "catalog_version",
                "record_count",
                "indexed_at",
                "fingerprint",
            )
            if all(local_metadata.get(key) == metadata.get(key) for key in identity_keys):
                manifest = _manifest_for(local, local_metadata)
                persistent_files = {
                    path.name: {"size": path.stat().st_size, "sha256": _sha256_file(path)}
                    for path in persistent
                }
                if persistent_files == manifest["files"]:
                    manifest_path(local).write_text(json.dumps(manifest, indent=2) + "\n")
                    with _index_lock(persistent[0].parent, "manifest"):
                        if not existing_manifest.exists():
                            temporary = existing_manifest.with_name(f".{MANIFEST_NAME}.copying")
                            temporary.write_text(json.dumps(manifest, indent=2) + "\n")
                            temporary.replace(existing_manifest)
                    LOG.info("Recovered index using existing validated local copy")
                    return manifest
        except (ValueError, OSError, IndexInfrastructureError):
            LOG.warning("Existing local copy cannot establish persistent integrity; recopying")
    stage_index_for_search(persistent_root, local_root, provider, fingerprint)
    return _read_json(existing_manifest, "recovered integrity manifest")


def build_index(
    provider_name: str,
    source: Path,
    root: Path,
    fingerprint: FingerprintConfig,
    limit: int | None = None,
    force: bool = False,
    scratch_root: Path | None = None,
) -> dict:
    provider = get(provider_name)
    fp_path, db_path, meta_path = index_paths(root, provider_name, fingerprint)
    fp_path.parent.mkdir(parents=True, exist_ok=True)
    source_path = provider.discover(source)
    catalog_version = provider.version(source_path) if hasattr(provider, "version") else "unknown"
    requested_fp = fingerprint.as_dict()
    if not force and fp_path.exists() and db_path.exists() and meta_path.exists():
        existing = json.loads(meta_path.read_text())
        if _compatible(existing, catalog_version, fingerprint, limit):
            LOG.info("Reusing existing compatible index %s", fp_path)
            return existing
        raise ValueError(
            "Existing index belongs to another catalogue/configuration; use --force or a new --index-root"
        )
    if scratch_root is not None:
        try:
            metadata = build_index(
                provider_name, source, scratch_root, fingerprint, limit, force, scratch_root=None
            )
        except ValueError:
            LOG.info("Replacing stale node-local build cache")
            metadata = build_index(
                provider_name, source, scratch_root, fingerprint, limit, True, scratch_root=None
            )
        local_paths = index_paths(scratch_root, provider_name, fingerprint)
        local_metadata = validate_index(local_paths, fingerprint)
        local_manifest_path = manifest_path(local_paths)
        if local_manifest_path.exists():
            local_manifest = _read_json(local_manifest_path, "local integrity manifest")
            _check_manifest_sizes(local_paths, local_manifest)
        else:
            local_manifest = _manifest_for(local_paths, local_metadata)
            local_manifest_path.write_text(json.dumps(local_manifest, indent=2) + "\n")
        _publish_index(local_paths, (fp_path, db_path, meta_path), local_manifest)
        return metadata
    build_fp = fp_path.with_suffix(".building.h5")
    build_db = db_path.with_suffix(".building.sqlite")
    build_meta = meta_path.with_suffix(".building.json")
    for path in (build_fp, build_db, build_meta):
        if path.exists():
            path.unlink()
    connection = sqlite3.connect(build_db)
    connection.execute(
        "CREATE TABLE compounds (internal_id INTEGER PRIMARY KEY, provider_id TEXT NOT NULL, smiles TEXT NOT NULL, catalog_version TEXT NOT NULL, properties_json TEXT NOT NULL)"
    )
    connection.execute("CREATE INDEX compounds_smiles_idx ON compounds(smiles)")
    count = 0

    def molecules():
        nonlocal count
        for count, record in enumerate(provider.records(source, limit), 1):
            connection.execute(
                "INSERT INTO compounds VALUES (?, ?, ?, ?, ?)",
                (
                    count,
                    record.provider_id,
                    record.smiles,
                    record.catalog_version,
                    json.dumps(record.properties),
                ),
            )
            if count % 10000 == 0:
                connection.commit()
                LOG.info("Indexed source records: %d", count)
            yield record.smiles, count

    try:
        create_db_file(
            molecules(),
            str(build_fp),
            "smiles",
            fingerprint.fpsim2_type,
            dict(fingerprint.fpsim2_params),
        )
        connection.commit()
    finally:
        connection.close()
    metadata = {
        "index_schema_version": 2,
        "provider": provider_name,
        "catalog_version": catalog_version,
        "record_count": count,
        "record_limit": limit,
        "fingerprint": requested_fp,
        "fpsim2_version": fpsim2_version,
        "rdkit_version": rdkit_version,
        "indexed_at": datetime.now(UTC).isoformat(),
        "source": str(source_path),
    }
    build_meta.write_text(json.dumps(metadata, indent=2) + "\n")
    build_fp.replace(fp_path)
    build_db.replace(db_path)
    build_meta.replace(meta_path)
    manifest = _manifest_for((fp_path, db_path, meta_path), metadata)
    manifest_path((fp_path, db_path, meta_path)).write_text(json.dumps(manifest, indent=2) + "\n")
    return metadata
