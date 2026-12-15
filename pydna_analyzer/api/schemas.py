"""Shared schemas and dependencies for the API."""

from __future__ import annotations

import tempfile
from dataclasses import dataclass
from pathlib import Path

from fastapi import Form, HTTPException, Query, UploadFile


@dataclass
class ResolvedFile:
    """Tracks a resolved file path and whether it needs cleanup."""

    path: Path
    is_temp: bool


@dataclass
class VCFOptions:
    """Optional VCF loader query parameters."""

    sample: str | None = None
    include_filtered: bool = False


async def _resolve_input(
    upload: UploadFile | None,
    path_str: str | None,
    default_suffix: str,
    label: str,
) -> ResolvedFile:
    """Shared logic for resolving file input from upload or local path."""
    if upload is not None:
        suffix = Path(upload.filename).suffix if upload.filename else default_suffix
        content = await upload.read()
        with tempfile.NamedTemporaryFile(delete=False, suffix=suffix) as tmp:
            tmp.write(content)
        return ResolvedFile(path=Path(tmp.name), is_temp=True)

    if path_str is not None:
        p = Path(path_str).resolve()
        if not p.exists():
            raise HTTPException(status_code=404, detail=f"File not found: {path_str}")
        if not p.is_file():
            raise HTTPException(status_code=422, detail=f"Not a regular file: {path_str}")
        return ResolvedFile(path=p, is_temp=False)

    raise HTTPException(
        status_code=422,
        detail=f"Provide either a {label} upload or a {label}_path form field.",
    )


async def resolve_file_input(
    file: UploadFile | None = None,
    file_path: str | None = Form(None),
) -> ResolvedFile:
    """Resolve DNA file input from either an upload or a local path."""
    return await _resolve_input(file, file_path, ".txt", "file")


async def resolve_weights_input(
    weights_file: UploadFile | None = None,
    weights_path: str | None = Form(None),
) -> ResolvedFile:
    """Resolve weights file input from either an upload or a local path."""
    return await _resolve_input(weights_file, weights_path, ".csv", "weights")


async def resolve_optional_weights_input(
    weights_file: UploadFile | None = None,
    weights_path: str | None = Form(None),
) -> ResolvedFile | None:
    """Resolve optional weights file input, returning None if omitted."""
    if weights_file is None and weights_path is None:
        return None
    return await _resolve_input(weights_file, weights_path, ".csv", "weights")


def resolve_vcf_options(
    sample: str | None = Query(None, description="VCF sample name or 0-based index"),
    include_filtered: bool = Query(False, description="Include non-PASS VCF variants"),
) -> VCFOptions:
    """Resolve optional VCF loader parameters from query string."""
    return VCFOptions(sample=sample, include_filtered=include_filtered)


def cleanup_temp(resolved: ResolvedFile | None) -> None:
    """Remove the temp file if it was created during upload resolution."""
    if resolved is not None and resolved.is_temp and resolved.path.exists():
        resolved.path.unlink()
