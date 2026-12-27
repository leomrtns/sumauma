"""Indexed, checksummed residue representations. See docs/store.md for the wire format."""

from array import array
from binascii import crc32
import json
import math
import mmap
import os
from pathlib import Path
import struct
import sys
from tempfile import NamedTemporaryFile
from typing import NamedTuple


_MAGIC = b"SMA\x01\r\n\x1a\n"
_HEADER = struct.Struct("<8sIIIQI")
_ENTRY = struct.Struct("<HHII")
_UINT32_MAX = (1 << 32) - 1


class Record(NamedTuple):
    """Original sequence, read-only native float32 rows and optional 3Di states."""

    sequence: str
    vectors: memoryview
    three_di: str | None


def _check_name(name):
    if not name or len(name) > 65535 or not all(33 <= c <= 126 for c in name):
        raise ValueError("expected a nonempty printable ASCII identifier without whitespace")


def _check_vectors(values, width):
    if not all(map(math.isfinite, values)):
        raise ValueError("embedding coordinates must be finite")
    if any(not any(values[i:i + width]) for i in range(0, len(values), width)):
        raise ValueError("embedding rows must have nonzero norm")


def _encode(matrix, length):
    # Reuse contiguous native float32 input. Convert other numeric inputs a
    # row at a time so jagged shapes cannot silently shift residue indices.
    try:
        view = memoryview(matrix)
    except TypeError:
        view = None
    if view is not None and view.ndim == 2 and view.c_contiguous and view.format in ("f", "d"):
        rows, width = view.shape
        if not rows or not width:
            raise ValueError("expected a nonempty matrix")
        values = view.cast("B").cast(view.format)
        if view.format == "d":
            values = array("f", values)
    else:
        values = array("f")
        rows = width = 0
        for rows, row in enumerate(matrix, 1):
            start = len(values)
            values.extend(row)
            if rows == 1:
                width = len(values)
            if len(values) - start != width or rows > length:
                raise ValueError("expected one equal-width row per residue")
    if rows != length or not 0 < width <= _UINT32_MAX:
        raise ValueError("expected one nonempty row per residue")
    _check_vectors(values, width)
    if sys.byteorder != "little":
        values = array("f", values)
        values.byteswap()
    return width, memoryview(values).cast("B")


def write_store(path, records, metadata):
    """Atomically write (identifier, sequence, matrix, optional states) tuples.

    Each record has four fields, with None for absent 3Di. Supply a JSON
    dictionary describing the model, layer and representation provenance.
    """
    if not isinstance(metadata, dict):
        raise TypeError("expected a metadata dictionary")
    info = json.dumps(metadata, allow_nan=False, separators=(",", ":"), sort_keys=True).encode("ascii")
    if len(info) > _UINT32_MAX:
        raise ValueError("metadata too large")
    path = Path(path)
    names = set()
    index = bytearray()
    width = None
    temp = NamedTemporaryFile(dir=path.parent, delete=False)
    try:
        with temp as output:
            output.write(bytes(_HEADER.size))
            output.write(info)
            for name, sequence, matrix, three_di in records:
                key = name.encode("ascii")
                _check_name(key)
                if key in names:
                    raise ValueError(f"duplicate identifier {name!r}")
                names.add(key)
                seq = sequence.encode("ascii")
                states = b"" if three_di is None else three_di.encode("ascii")
                if not seq.isalpha() or len(seq) > _UINT32_MAX:
                    raise ValueError("expected a nonempty ungapped sequence of ASCII letters")
                if three_di is not None and (len(states) != len(seq) or not states.isalpha()):
                    raise ValueError("expected one 3Di letter per residue")
                columns, data = _encode(matrix, len(seq))
                if width is not None and columns != width:
                    raise ValueError("records must share an embedding width")
                width = columns
                checksum = crc32(data, crc32(states, crc32(seq)))
                output.write(seq)
                output.write(states)
                output.write(data)
                index.extend(_ENTRY.pack(len(key), int(bool(states)), len(seq), checksum))
                index.extend(key + b"\0")
            if not names or len(names) > _UINT32_MAX:
                raise ValueError("expected between 1 and 2^32-1 records")
            header = _HEADER.pack(_MAGIC, width, len(names), len(info), output.tell(), 0)[:-4]
            output.write(index)
            output.seek(0)
            output.write(header + struct.pack("<I", crc32(index, crc32(info, crc32(header)))))
        os.replace(temp.name, path)
    except BaseException:
        Path(temp.name).unlink(missing_ok=True)
        raise


class Store:
    """Read a store by identifier or iterate its identifiers in write order.

    A returned vector view retains the read-only mapping after the store
    closes. Never truncate or modify the mapped file in place.
    """

    def __init__(self, path):
        with open(path, "rb") as stream:
            self._data = mmap.mmap(stream.fileno(), 0, access=mmap.ACCESS_READ)
        try:
            self._parse()
        except BaseException:
            self.close()
            raise

    def _parse(self):
        data = self._data
        if len(data) < _HEADER.size:
            raise ValueError("truncated store header")
        magic, width, count, info_size, offset, check = _HEADER.unpack_from(data)
        start = _HEADER.size + info_size
        if magic != _MAGIC or not width or not count or not start < offset < len(data):
            raise ValueError("invalid store header")
        info = data[_HEADER.size:start]
        if crc32(memoryview(data)[offset:], crc32(info, crc32(data[:_HEADER.size - 4]))) != check:
            raise ValueError("store index or metadata checksum mismatch")
        if not info.startswith(b"{") or not info.endswith(b"}") or not info.isascii():
            raise ValueError("invalid store metadata")
        self.metadata = json.loads(info.decode("ascii"))
        if not isinstance(self.metadata, dict):
            raise ValueError("invalid store metadata")
        self.dimensions = width
        self._index = {}
        pos = offset
        for _ in range(count):
            if pos + _ENTRY.size > len(data):
                raise ValueError("truncated store index")
            size, states, rows, checksum = _ENTRY.unpack_from(data, pos)
            pos += _ENTRY.size
            if pos + size >= len(data) or data[pos + size] or states > 1 or not rows:
                raise ValueError("invalid store index")
            key = data[pos:pos + size]
            _check_name(key)
            name = key.decode("ascii")
            pos += size + 1
            end = start + rows * (1 + states + 4 * width)
            if name in self._index or end > offset:
                raise ValueError("duplicate identifier or out-of-bounds record")
            self._index[name] = (start, end, rows, states, checksum)
            start = end
        if pos != len(data) or start != offset:
            raise ValueError("store size mismatch")

    def __len__(self):
        return len(self._index)

    def __iter__(self):
        return iter(self._index)

    def __contains__(self, name):
        return name in self._index

    def __getitem__(self, name):
        if self._data is None:
            raise ValueError("store is closed")
        start, end, rows, states, checksum = self._index[name]
        block = memoryview(self._data)[start:end]
        if crc32(block) != checksum:
            raise ValueError(f"checksum mismatch for {name!r}")
        sequence = bytes(block[:rows])
        three_di = bytes(block[rows:2 * rows]) if states else None
        if not sequence.isalpha() or (states and not three_di.isalpha()):
            raise ValueError(f"invalid sequence or 3Di for {name!r}")
        raw = block[rows * (1 + states):]
        if sys.byteorder != "little":
            native = array("f")
            native.frombytes(raw)
            native.byteswap()
            raw = memoryview(native).cast("B").toreadonly()
        _check_vectors(raw.cast("f"), self.dimensions)
        vectors = raw.cast("f", (rows, self.dimensions))
        return Record(sequence.decode("ascii"), vectors, three_di.decode("ascii") if states else None)

    def write_fasta(self, stream, *, three_di=False):
        """Export residues or 3Di states to an open text stream in write order."""
        if three_di and not all(entry[3] for entry in self._index.values()):
            raise ValueError("missing 3Di states")
        for name in self:
            record = self[name]
            stream.write(f">{name}\n{record.three_di if three_di else record.sequence}\n")

    def __enter__(self):
        if self._data is None:
            raise ValueError("store is closed")
        return self

    def __exit__(self, *exc):
        self.close()

    def close(self):
        """Release the mapping when no vector views remain."""
        self._data = None
