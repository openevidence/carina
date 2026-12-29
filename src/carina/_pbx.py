"""Zero-dependency reference reader for PBX v1 (.pbx) cell files.

Implements the exact PBX1 v1 binary specification using only Python's standard
library (`zlib`, `struct`, `json`, `base64`, `urllib.request`) plus `numpy`
(with optional `scipy.sparse`, `anndata`/`pandas`, and `zstandard`/`compression.zstd`
or `panbiota_atlas` when available).

Key guarantees:
- Works identically on local paths (`str | os.PathLike`) and HTTP(S) Range URLs.
- Verifies header, directory, and block CRC-32 checksums on every read.
- Streams cell chunks natively via Zstandard (`compression.zstd` on Python 3.14+
  or `zstandard`) when installed, and transparently falls back to deflate-raw
  gene shards (pure stdlib `zlib`, zero extra dependencies) for bit-identical counts.
- Safe to vendor directly into any package as `_pbx.py` (no new mandatory deps,
  zero external portal coupling).
"""
from __future__ import annotations

import base64
import json
import math
import os
import struct
import urllib.request
import zlib
from pathlib import Path
from typing import Any, Iterator

import numpy as np

MAGIC = b"PBX1\x00\x00\x00\x00"
VERSION = 1
HEADER = struct.Struct("<8sHHIQIIIIIIQII")
HEADER_LENGTH = 64
CODEC_NONE, CODEC_ZSTD, CODEC_DEFLATE = 0, 1, 2
ESCAPE = 255
FRONT_READ = 256 * 1024

DTYPES = {
    "f32": "<f4", "f64": "<f8", "u8": "|u1", "i8": "|i1",
    "u16": "<u2", "u32": "<u4", "i32": "<i4",
}
_HELD_BACK_PREFIXES = ("rheon_", "X_rheon_")
HELD_BACK_BLOCKS = frozenset({
    "cell/pseudotime", "flow", "cell/flow", "branch", "cell/branch",
    "fates", "cell/fates", "fate_entropy", "cell/fate_entropy",
    "cyclic_phase", "cell/cyclic_phase", "growth_rate", "cell/growth_rate",
})


class PbxError(ValueError):
    """Raised when a .pbx file is invalid, truncated, or fails CRC-32 verification."""


def is_pbx_source(obj: Any) -> bool:
    """Return True when `obj` is a `.pbx` file path, `.pbx` HTTP(S) URL, or has PBX1 magic."""
    if isinstance(obj, PbxReader):
        return True
    if isinstance(obj, (str, os.PathLike)):
        s = os.fspath(obj)
        low = s.split("?", 1)[0].lower()
        if low.endswith(".pbx"):
            return True
        if not low.startswith(("http://", "https://")) and os.path.isfile(s):
            try:
                with open(s, "rb") as fh:
                    return fh.read(8) == MAGIC
            except OSError:
                return False
    return False


def _has_zstd() -> bool:
    try:
        from compression import zstd as _  # noqa: F401
        return True
    except Exception:
        pass
    try:
        import zstandard as _  # noqa: F401
        return True
    except Exception:
        return False


def _decompress(data: bytes, codec: int, raw_size: int) -> bytes:
    if codec == CODEC_NONE:
        out = bytes(data)
    elif codec == CODEC_DEFLATE:
        if raw_size < 0 or raw_size > 1032 * max(len(data), 1):
            raise PbxError(
                f"Declared deflate raw_size {raw_size} exceeds RFC 1951 1032:1 ceiling for {len(data)} compressed bytes"
            )
        dec = zlib.decompressobj(-15)
        try:
            out = dec.decompress(data, raw_size + 1)
            if len(out) <= raw_size:
                out += dec.flush()
        except zlib.error as exc:
            raise PbxError(f"Corrupt deflate stream in .pbx block: {exc}") from exc
        if len(out) > raw_size or not dec.eof or dec.unconsumed_tail:
            raise PbxError(f"Deflate stream length exceeds declared raw_size {raw_size}")
    elif codec == CODEC_ZSTD:
        if raw_size < 0:
            raise PbxError(f"Negative declared Zstd raw_size {raw_size}")
        out = None
        try:
            from compression import zstd as _py_zstd
        except ImportError:
            _py_zstd = None
        if _py_zstd is not None:
            try:
                out = _py_zstd.decompress(data)
            except Exception as exc:
                raise PbxError(f"Corrupt Zstandard stream in .pbx block: {exc}") from exc
        if out is None:
            try:
                import zstandard
            except ImportError as exc:
                raise PbxError(
                    "Reading Zstandard-compressed .pbx cell chunks directly requires `zstandard` "
                    "(or Python 3.14 `compression.zstd`); install `zstandard` or use `read_counts()` "
                    "which falls back automatically to deflate-raw gene shards."
                ) from exc
            try:
                out = zstandard.ZstdDecompressor().decompress(data, max_output_size=raw_size)
            except Exception as exc:
                raise PbxError(f"Corrupt Zstandard stream in .pbx block: {exc}") from exc
    else:
        raise PbxError(f"Unsupported .pbx codec {codec}")
    if len(out) != raw_size:
        raise PbxError(f"Unpacked block length {len(out)} != directory size {raw_size}")
    return out


def _unshuffle(buf: np.ndarray, dtype: np.dtype) -> np.ndarray:
    w = dtype.itemsize
    if w == 1:
        return buf.view(dtype)
    n = buf.size // w
    if w == 2:
        return buf[:n].astype(np.uint16).__ior__(buf[n:].astype(np.uint16) << np.uint16(8)).view(dtype)
    return np.ascontiguousarray(buf.reshape(w, n).T).reshape(-1).view(dtype)


def _decode_array(raw: bytes, spec: dict[str, Any]) -> Any:
    at, size = int(spec["at"]), int(spec["bytes"])
    if at < 0 or size < 0 or at + size > len(raw):
        raise PbxError(f"{spec.get('name', '?')}: array slice [{at}:{at + size}] out of bounds for raw block ({len(raw)} bytes)")
    shape = [int(d) for d in spec["shape"]]
    if any(d < 0 for d in shape):
        raise PbxError(f"{spec.get('name', '?')}: negative array dimension in shape {shape}")
    if spec["dtype"] == "utf8":
        if len(shape) != 1:
            raise PbxError(f"{spec.get('name', '?')}: utf8 array must be 1D, got shape {shape}")
        n = shape[0]
        out = raw[at : at + size].decode("utf-8").split("\n") if n else []
        if len(out) != n:
            raise PbxError(f"{spec['name']}: decoded {len(out)} strings, expected {n}")
        return out
    if spec["dtype"] not in DTYPES:
        raise PbxError(f"{spec.get('name', '?')}: unsupported dtype {spec['dtype']!r}")
    dt = np.dtype(DTYPES[spec["dtype"]])
    expected_bytes = math.prod(shape) * dt.itemsize
    if expected_bytes != size:
        raise PbxError(f"{spec.get('name', '?')}: shape {shape} * {dt.itemsize} = {expected_bytes} != declared bytes {size}")
    buf = np.frombuffer(raw, np.uint8, size, at)
    arr = _unshuffle(buf, dt) if spec.get("filter") == "shuffle" else buf.view(dt)
    return arr.reshape(shape).copy()


def _validate_shard_table(t: dict[str, Any], axis: int, label: str) -> list[int]:
    starts = t.get("start")
    if not isinstance(starts, list) or len(starts) < 2:
        raise PbxError(f"Malformed PBX {label} shard starts table")
    n_sh = len(starts) - 1
    for fld in ("offset", "size", "raw", "crc", "values"):
        vals = t.get(fld)
        if not isinstance(vals, list) or len(vals) != n_sh:
            raise PbxError(f"Malformed PBX {label} shard {fld} length")
    if int(starts[0]) != 0 or int(starts[-1]) != axis:
        raise PbxError(f"PBX {label} shard starts [{starts[0]}..{starts[-1]}] do not cover axis [0..{axis}]")
    out = [int(x) for x in starts]
    for i in range(n_sh):
        if out[i + 1] < out[i]:
            raise PbxError(f"PBX {label} shard starts are not monotonic at shard {i}: {out[i]} -> {out[i + 1]}")
        if int(t["values"][i]) < 0 or int(t["size"][i]) < 0 or int(t["raw"][i]) < 0:
            raise PbxError(f"Negative length/values in PBX {label} shard {i}")
    return out


def _decode_shard(
    raw: bytes, rows: int, nnz: int, width: int, lut: np.ndarray, *, axis_limit: int | None = None
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    b = np.frombuffer(raw, np.uint8)
    if rows < 0 or nnz < 0 or width not in (2, 4):
        raise PbxError(f"Malformed PBX shard: rows={rows} nnz={nnz} width={width} raw={b.size}")
    p = 4 * rows
    q = p + width * nnz
    if q + nnz > b.size:
        raise PbxError(f"Malformed PBX shard: rows={rows} nnz={nnz} width={width} raw={b.size}")
    sizes = _unshuffle(b[:p], np.dtype("<u4"))
    if int(np.sum(sizes, dtype=np.uint64)) != nnz:
        raise PbxError(f"PBX shard row sizes sum != nnz ({nnz})")
    dt = np.dtype("<u2") if width == 2 else np.dtype("<u4")
    gaps = _unshuffle(b[p:q], dt)
    index = np.cumsum(gaps, dtype=dt)
    if axis_limit is not None and index.size > 0:
        hi = int(index.max())
        if hi >= axis_limit or hi > 0x7FFFFFFF:
            raise PbxError(f"PBX shard index {hi} out of bounds for axis length {axis_limit}")
        indptr = np.empty(rows + 1, dtype=np.int64)
        indptr[0] = 0
        np.cumsum(sizes, dtype=np.int64, out=indptr[1:])
        for r_i in range(rows):
            a_i, b_i = int(indptr[r_i]), int(indptr[r_i + 1])
            if b_i - a_i > 1:
                row_idx = index[a_i:b_i]
                if not bool(np.all(row_idx[1:] > row_idx[:-1])):
                    raise PbxError(f"PBX shard row {r_i} indices are not strictly increasing")
    codes = b[q : q + nnz]
    values = lut[codes].copy()
    n_esc = int(np.count_nonzero(codes == ESCAPE))
    if n_esc > 0:
        esc_bytes = b[q + nnz :]
        if esc_bytes.size != 4 * n_esc:
            raise PbxError(f"PBX shard escape payload length {esc_bytes.size} != {4 * n_esc}")
        values[codes == ESCAPE] = _unshuffle(esc_bytes, np.dtype("<f4"))
    return sizes, index, values


class _FileSource:
    def __init__(self, path: str | os.PathLike[str]):
        self.path = os.fspath(path)
        self._fh = open(self.path, "rb")

    def read(self, offset: int, length: int) -> bytes:
        self._fh.seek(offset)
        return self._fh.read(length)

    def close(self) -> None:
        if not self._fh.closed:
            self._fh.close()


class _HttpRangeSource:
    def __init__(self, url: str, timeout: float = 60.0):
        self.url = url
        self.timeout = timeout

    def read(self, offset: int, length: int) -> bytes:
        if length <= 0:
            return b""
        req = urllib.request.Request(
            self.url,
            headers={"Range": f"bytes={offset}-{offset + length - 1}"},
        )
        with urllib.request.urlopen(req, timeout=self.timeout) as resp:
            return resp.read()

    def close(self) -> None:
        pass


class PbxReader:
    """Lightweight reader for PBX v1 (.pbx) files and HTTP(S) Range URLs."""

    def __init__(self, source: str | os.PathLike[str]):
        s = os.fspath(source)
        self.path = s
        self._source = _HttpRangeSource(s) if s.lower().startswith(("http://", "https://")) else _FileSource(s)
        try:
            self._front = self._source.read(0, FRONT_READ)
            if len(self._front) < HEADER_LENGTH or self._front[:8] != MAGIC:
                raise PbxError(f"Not a PBX v1 file: {s}")
            h = HEADER.unpack(self._front[:HEADER_LENGTH])
            if (zlib.crc32(self._front[: HEADER_LENGTH - 4]) & 0xFFFFFFFF) != h[13]:
                raise PbxError("PBX header CRC-32 mismatch")
            self.version, self.flags, self.n_cells, self.n_genes = int(h[1]), int(h[3]), int(h[4]), int(h[5])
            if self.version != VERSION:
                raise PbxError(f"Unsupported PBX version {self.version} (expected {VERSION})")
            if self.n_cells > 0x7FFFFFFF or self.n_genes > 0x7FFFFFFF:
                raise PbxError(f"PBX dimension exceeds int32 bound: n_cells={self.n_cells} n_genes={self.n_genes}")
            dir_offset, dir_length, dir_raw, dir_crc = int(h[6]), int(h[7]), int(h[8]), int(h[9])
            self.data_offset, self.file_length, self.front_length = int(h[10]), int(h[11]), int(h[12])
            if dir_offset < HEADER_LENGTH or self.file_length < self.data_offset or dir_offset + dir_length > self.data_offset:
                raise PbxError(f"Malformed PBX header layout: dir=[{dir_offset}+{dir_length}] data_offset={self.data_offset} file_length={self.file_length}")
            if isinstance(self._source, _FileSource):
                actual_len = os.path.getsize(self._source.path)
                if actual_len < self.file_length:
                    raise PbxError(f"Truncated PBX file {s}: {actual_len} bytes < header file_length {self.file_length}")
            packed = self._fetch(dir_offset, dir_length)
            if (zlib.crc32(packed) & 0xFFFFFFFF) != dir_crc:
                raise PbxError("PBX directory CRC-32 mismatch")
            self.directory: dict[str, Any] = json.loads(_decompress(packed, CODEC_DEFLATE, dir_raw))
            self.meta: dict[str, Any] = dict(self.directory.get("meta", {}))
            self.meta.pop("flow", None)
            if isinstance(self.meta.get("tools"), dict):
                self.meta["tools"] = {k: v for k, v in self.meta["tools"].items() if k != "rheon"}
            self.blocks: dict[str, dict[str, Any]] = {
                b["name"]: b
                for b in self.directory.get("blocks", [])
                if b["name"] not in HELD_BACK_BLOCKS and not str(b.get("source", "")).startswith(_HELD_BACK_PREFIXES)
            }
            self._lut = np.zeros(256, np.float32)
            c = self.directory.get("counts")
            if c:
                d = np.frombuffer(base64.b64decode(c["dictionary"]), "<f4")
                self._lut[: d.size] = d
        except Exception:
            self.close()
            raise

    def close(self) -> None:
        self._source.close()

    def __enter__(self) -> "PbxReader":
        return self

    def __exit__(self, *_: Any) -> None:
        self.close()

    def _fetch(self, offset: int, size: int) -> bytes:
        if offset < 0 or size < 0 or (self.file_length and offset + size > self.file_length):
            raise PbxError(f"PBX read out of bounds: offset={offset} size={size} file_length={self.file_length}")
        if offset + size <= len(self._front):
            return self._front[offset : offset + size]
        out = self._source.read(offset, size)
        if len(out) != size:
            raise PbxError(f"Truncated PBX read at {offset}: wanted {size} bytes, got {len(out)}")
        return out

    def _read_block(self, name: str) -> dict[str, Any]:
        b = self.blocks[name]
        packed = self._fetch(self.data_offset + int(b["offset"]), int(b["size"]))
        if (zlib.crc32(packed) & 0xFFFFFFFF) != int(b["crc"]):
            raise PbxError(f"CRC-32 mismatch on block {name!r}")
        raw = _decompress(packed, int(b["codec"]), int(b["raw"]))
        return {a["name"]: _decode_array(raw, a) for a in b["arrays"]}

    @property
    def cell_columns(self) -> list[str]:
        return [n[5:] for n in self.blocks if n.startswith("cell/")]

    def gene_names(self) -> list[str]:
        if "gene/name" in self.blocks:
            return list(next(iter(self._read_block("gene/name").values())))
        return [f"gene_{i}" for i in range(self.n_genes)]

    def gene_ids(self) -> list[str]:
        ids = (
            list(next(iter(self._read_block("gene/id").values())))
            if "gene/id" in self.blocks
            else self.gene_names()
        )
        if len(set(ids)) != len(ids):
            raise PbxError(f"Duplicate gene/id entries detected in .pbx ({len(ids)} total, {len(set(ids))} unique)")
        return ids

    def barcodes(self) -> list[str]:
        if "cell/barcode" in self.blocks:
            return list(next(iter(self._read_block("cell/barcode").values())))
        return [str(i) for i in range(self.n_cells)]

    def xy(self) -> np.ndarray | None:
        return next(iter(self._read_block("cell/xy").values())) if "cell/xy" in self.blocks else None

    def spatial(self) -> np.ndarray | None:
        return next(iter(self._read_block("cell/spatial").values())) if "cell/spatial" in self.blocks else None

    def latent(self) -> np.ndarray | None:
        return next(iter(self._read_block("latent").values())) if "latent" in self.blocks else None

    def cell_column(self, name: str) -> Any:
        b = self.blocks[f"cell/{name}"]
        arr = next(iter(self._read_block(b["name"]).values()))
        if "categories" in b:
            cats = np.asarray(b["categories"], dtype=object)
            return cats[arr]
        return arr


    def gene_detected(self) -> np.ndarray:
        """Return uint32 array `[n_genes]` of cells expressing each gene (`count > 0.5`)."""
        if "gene/detected" in self.blocks:
            return np.asarray(next(iter(self._read_block("gene/detected").values())), dtype=np.uint32)
        c = self.directory.get("counts")
        if not c or "genes" not in c:
            return np.zeros(self.n_genes, dtype=np.uint32)
        t_genes = c["genes"]
        starts = _validate_shard_table(t_genes, self.n_genes, "gene")
        width = int(t_genes["index_width"])
        codec = int(t_genes["codec"])
        det = np.zeros(self.n_genes, dtype=np.uint32)
        for i in range(len(starts) - 1):
            a, b = int(starts[i]), int(starts[i + 1])
            packed = self._fetch(self.data_offset + int(t_genes["offset"][i]), int(t_genes["size"][i]))
            if (zlib.crc32(packed) & 0xFFFFFFFF) != int(t_genes["crc"][i]):
                raise PbxError(f"CRC-32 mismatch on gene shard {i}")
            raw = _decompress(packed, codec, int(t_genes["raw"][i]))
            sizes, _, vals = _decode_shard(raw, b - a, int(t_genes["values"][i]), width, self._lut, axis_limit=self.n_cells)
            pos = 0
            for j, sz in enumerate(sizes):
                n_sz = int(sz)
                if n_sz > 0:
                    sl = vals[pos : pos + n_sz]
                    is_prot = str(self.meta.get("modality", "")).lower() == "proteomics"
                    det[a + j] = np.uint32(np.count_nonzero(np.isfinite(sl)) if is_prot else np.count_nonzero(sl > 0.5))
                    pos += n_sz
        return det

    def read_counts_csc_arrays(self) -> tuple[np.ndarray, np.ndarray, np.ndarray, tuple[int, int]]:
        """Return pure-NumPy `(data, indices, indptr, (n_cells, n_genes))` CSC count arrays (zero SciPy)."""
        c = self.directory.get("counts")
        if not c or "genes" not in c:
            return (
                np.empty(0, dtype=np.float32),
                np.empty(0, dtype=np.int32),
                np.zeros(self.n_genes + 1, dtype=np.int64),
                (self.n_cells, self.n_genes),
            )
        t_genes = c["genes"]
        starts = _validate_shard_table(t_genes, self.n_genes, "gene")
        width = int(t_genes["index_width"])
        codec = int(t_genes["codec"])
        total_nnz = int(sum(int(v) for v in t_genes["values"]))
        g_indptr = np.empty(self.n_genes + 1, dtype=np.int64)
        g_indptr[0] = 0
        g_indices = np.empty(total_nnz, dtype=np.int32)
        g_data = np.empty(total_nnz, dtype=np.float32)
        pos = 0
        for i in range(len(starts) - 1):
            a, b = int(starts[i]), int(starts[i + 1])
            packed = self._fetch(self.data_offset + int(t_genes["offset"][i]), int(t_genes["size"][i]))
            if (zlib.crc32(packed) & 0xFFFFFFFF) != int(t_genes["crc"][i]):
                raise PbxError(f"CRC-32 mismatch on gene shard {i}")
            raw = _decompress(packed, codec, int(t_genes["raw"][i]))
            sizes, idx, vals = _decode_shard(raw, b - a, int(t_genes["values"][i]), width, self._lut, axis_limit=self.n_cells)
            nnz = vals.size
            np.cumsum(sizes, dtype=np.int64, out=g_indptr[a + 1 : b + 1])
            g_indptr[a + 1 : b + 1] += pos
            g_indices[pos : pos + nnz] = idx.astype(np.int32, copy=False)
            g_data[pos : pos + nnz] = vals
            pos += nnz
        return g_data, g_indices, g_indptr, (self.n_cells, self.n_genes)

    def iter_cell_chunks(self) -> Iterator[tuple[int, int, np.ndarray, np.ndarray, np.ndarray]]:
        """Yield `(row_start, row_end, indptr, indices, data)` CSR chunks over cells."""
        c = self.directory.get("counts")
        if not c or "cells" not in c:
            return
        t = c["cells"]
        starts = _validate_shard_table(t, self.n_cells, "cell")
        width = int(t["index_width"])
        codec = int(t["codec"])
        for i in range(len(starts) - 1):
            a, b = int(starts[i]), int(starts[i + 1])
            packed = self._fetch(self.data_offset + int(t["offset"][i]), int(t["size"][i]))
            if (zlib.crc32(packed) & 0xFFFFFFFF) != int(t["crc"][i]):
                raise PbxError(f"CRC-32 mismatch on cell chunk {i}")
            raw = _decompress(packed, codec, int(t["raw"][i]))
            sizes, idx, vals = _decode_shard(raw, b - a, int(t["values"][i]), width, self._lut, axis_limit=self.n_genes)
            indptr = np.empty(b - a + 1, dtype=np.int64)
            indptr[0] = 0
            np.cumsum(sizes, dtype=np.int64, out=indptr[1:])
            yield a, b, indptr, idx.astype(np.int32, copy=False), vals

    def read_counts_csr(self, *, force_gene_fallback: bool = False):
        """Return full `(n_cells, n_genes)` float32 `scipy.sparse.csr_matrix`."""
        from scipy import sparse

        c = self.directory.get("counts")
        if not c:
            return sparse.csr_matrix((self.n_cells, self.n_genes), dtype=np.float32)

        t_cells = c.get("cells")
        can_use_cells = (
            not force_gene_fallback
            and t_cells is not None
            and (int(t_cells["codec"]) != CODEC_ZSTD or _has_zstd())
        )
        if can_use_cells:
            _validate_shard_table(t_cells, self.n_cells, "cell")
            total_nnz = int(sum(int(v) for v in t_cells["values"]))
            indptr = np.empty(self.n_cells + 1, dtype=np.int64)
            indptr[0] = 0
            indices = np.empty(total_nnz, dtype=np.int32)
            data = np.empty(total_nnz, dtype=np.float32)
            pos = 0
            for a, b, sub_ptr, sub_idx, sub_val in self.iter_cell_chunks():
                nnz = sub_val.size
                indptr[a + 1 : b + 1] = pos + sub_ptr[1:]
                indices[pos : pos + nnz] = sub_idx
                data[pos : pos + nnz] = sub_val
                pos += nnz
            return sparse.csr_matrix((data, indices, indptr), shape=(self.n_cells, self.n_genes))

        # Pure-stdlib fallback via deflate-raw gene shards (zero external dependencies)
        t_genes = c["genes"]
        starts = _validate_shard_table(t_genes, self.n_genes, "gene")
        width = int(t_genes["index_width"])
        codec = int(t_genes["codec"])
        total_nnz = int(sum(int(v) for v in t_genes["values"]))
        g_indptr = np.empty(self.n_genes + 1, dtype=np.int64)
        g_indptr[0] = 0
        g_indices = np.empty(total_nnz, dtype=np.int32)
        g_data = np.empty(total_nnz, dtype=np.float32)
        pos = 0
        for i in range(len(starts) - 1):
            a, b = int(starts[i]), int(starts[i + 1])
            packed = self._fetch(self.data_offset + int(t_genes["offset"][i]), int(t_genes["size"][i]))
            if (zlib.crc32(packed) & 0xFFFFFFFF) != int(t_genes["crc"][i]):
                raise PbxError(f"CRC-32 mismatch on gene shard {i}")
            raw = _decompress(packed, codec, int(t_genes["raw"][i]))
            sizes, idx, vals = _decode_shard(raw, b - a, int(t_genes["values"][i]), width, self._lut, axis_limit=self.n_cells)
            nnz = vals.size
            np.cumsum(sizes, dtype=np.int64, out=g_indptr[a + 1 : b + 1])
            g_indptr[a + 1 : b + 1] += pos
            g_indices[pos : pos + nnz] = idx.astype(np.int32, copy=False)
            g_data[pos : pos + nnz] = vals
            pos += nnz
        return sparse.csc_matrix((g_data, g_indices, g_indptr), shape=(self.n_cells, self.n_genes)).tocsr()

    def to_dict(self, *, load_counts: bool = True) -> dict[str, Any]:
        """Return a plain dict `{X, obs, var, obsm, uns}` usable without `anndata` or `pandas`."""
        obs: dict[str, Any] = {}
        obsm: dict[str, np.ndarray] = {}
        for col in self.cell_columns:
            if col == "barcode":
                continue
            b = self.blocks[f"cell/{col}"]
            arr = next(iter(self._read_block(b["name"]).values()))
            if "categories" in b:
                obs[col] = np.asarray(b["categories"], dtype=object)[arr]
            elif isinstance(arr, np.ndarray) and arr.ndim > 1:
                obsm["spatial" if col == "spatial" else f"X_{col}"] = arr
            else:
                obs[col] = arr
        lat = self.latent()
        if lat is not None:
            obsm["X_latent"] = lat
        var: dict[str, Any] = {"gene_name": self.gene_names(), "gene_id": self.gene_ids()}
        if "gene/svg" in self.blocks:
            b_svg = self.blocks["gene/svg"]
            svg = self._read_block("gene/svg")
            var["svg_qval"] = svg["qval"]
            cats = b_svg.get("categories")
            var["svg_category"] = np.asarray(cats, dtype=object)[svg["category"]] if cats else svg["category"]
        return {
            "X": self.read_counts_csr() if load_counts else None,
            "barcodes": self.barcodes(),
            "obs": obs,
            "var": var,
            "obsm": obsm,
            "uns": {"pbx": dict(self.meta)},
            "shape": (self.n_cells, self.n_genes),
        }

    def to_anndata(self, *, load_counts: bool = True):
        """Materialize as an `anndata.AnnData` matching `panbiota_atlas.PbxFile.to_anndata()`."""
        import anndata as ad
        import pandas as pd

        obs: dict[str, Any] = {}
        obsm: dict[str, np.ndarray] = {}
        for col in self.cell_columns:
            if col == "barcode":
                continue
            b = self.blocks[f"cell/{col}"]
            arr = next(iter(self._read_block(b["name"]).values()))
            if "categories" in b:
                obs[col] = pd.Categorical.from_codes(arr, b["categories"])
            elif isinstance(arr, np.ndarray) and arr.ndim > 1:
                obsm["spatial" if col == "spatial" else f"X_{col}"] = arr
            else:
                obs[col] = arr
        lat = self.latent()
        if lat is not None:
            obsm["X_latent"] = lat
        X = self.read_counts_csr() if load_counts else None
        a = ad.AnnData(
            X=X,
            obs=pd.DataFrame(obs, index=pd.Index(self.barcodes(), name="barcode")),
            var=pd.DataFrame({"gene_name": self.gene_names()}, index=pd.Index(self.gene_ids(), name="gene_id")),
            obsm=obsm,
        )
        if "gene/svg" in self.blocks:
            b_svg = self.blocks["gene/svg"]
            svg = self._read_block("gene/svg")
            a.var["svg_qval"] = svg["qval"]
            cats = b_svg.get("categories")
            a.var["svg_category"] = (
                pd.Categorical.from_codes(svg["category"], cats) if cats else pd.Categorical(svg["category"])
            )
        a.uns["pbx"] = {k: v for k, v in self.meta.items() if isinstance(v, (str, int, float))}
        return a


def read_pbx(source: str | os.PathLike[str], *, as_anndata: bool = False, load_counts: bool = True) -> Any:
    """Open a `.pbx` file or URL and return an `AnnData` (if `as_anndata=True`) or plain dict."""
    with PbxReader(source) as r:
        return r.to_anndata(load_counts=load_counts) if as_anndata else r.to_dict(load_counts=load_counts)


def open_pbx(source: str | os.PathLike[str], *, prefer_panbiota_atlas: bool = True) -> Any:
    """Open a `.pbx` file or HTTP(S) URL, delegating to `panbiota_atlas.PbxFile` when available."""
    if prefer_panbiota_atlas:
        try:
            import panbiota_atlas  # type: ignore[import-not-found]
            if hasattr(panbiota_atlas, "PbxFile"):
                return panbiota_atlas.PbxFile(os.fspath(source))
        except Exception:
            pass
    return PbxReader(source)
