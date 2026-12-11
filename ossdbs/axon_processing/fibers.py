# Copyright 2026 Julius Zimmermann
# SPDX-License-Identifier: GPL-3.0-or-later

"""Fiber (streamline) input for axon allocation.

This module defines :class:`FiberBundle`, the validated in-memory form of one
pathway's fibers, and :func:`read_leaddbs_fibers`, which reads fiber files in
the Lead-DBS format. Readers for other formats are expected to return
:class:`FiberBundle` objects as well, so that the axon allocation only ever
deals with validated input.

The file format is described in the documentation page *Axon models*,
section *Fiber input files*.
"""

import logging
import numbers
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

import h5py
import numpy as np
import scipy.io
from scipy.io.matlab import MatReadError, mat_struct

_logger = logging.getLogger(__name__)

__all__ = ("AxonInputError", "FiberBundle", "read_leaddbs_fibers")


class AxonInputError(ValueError):
    """Input for axon allocation is missing, malformed or inconsistent.

    The message names the offending file (and tract, if applicable) and the
    field that failed validation.
    """


@dataclass
class FiberBundle:
    """Fibers (streamlines) of one pathway, validated for axon allocation.

    All fields are validated when the object is created. Invalid input raises
    :class:`AxonInputError`.

    Attributes
    ----------
    name : str
        Name of the pathway. It is used as the group name in the HDF5 file
        of allocated axons, hence it must be non-empty and must not
        contain ``/``.
    streamlines : list of numpy.ndarray
        One array of shape ``(n_i, 3)`` per fiber with the point coordinates
        in mm, in the coordinate space of the volume conductor model.
        Each fiber needs at least two points and finite coordinates.
        The array data type is kept as given.
    ids : numpy.ndarray
        One integer ID per fiber, in the same order as ``streamlines``.
        The IDs are stored with the allocated axons and written back to
        Lead-DBS, which uses them to map activation results onto its fibers.
        They must be unique. Floating-point IDs are accepted if they are
        whole numbers and are converted to integers.
    orig_count : int
        Number of fibers of the pathway before any pre-filtering, for
        example in the full connectome. It is the reference for the
        percentage of activated fibers and therefore must not be smaller
        than the number of fibers in the bundle.

    Notes
    -----
    A bundle without fibers is valid. Lead-DBS produces empty pathways when
    a tract does not pass close to any active contact.

    The coordinate space cannot be verified here because the bundle holds
    no reference image. Readers check what their format allows, and
    points outside the model domain are flagged later during the
    point analysis.

    Examples
    --------
    >>> import numpy as np
    >>> bundle = FiberBundle(
    ...     name="my_tract",
    ...     streamlines=[np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 1.0]])],
    ...     ids=np.array([1]),
    ...     orig_count=1,
    ... )
    >>> bundle.n_streamlines
    1
    """

    name: str
    streamlines: list[np.ndarray]
    ids: np.ndarray
    orig_count: int

    def __post_init__(self) -> None:
        """Validate all fields."""
        self._validate_name()
        self._validate_streamlines()
        self._validate_ids()
        self._validate_orig_count()

    @property
    def n_streamlines(self) -> int:
        """Number of fibers in the bundle."""
        return len(self.streamlines)

    def _error(self, message: str) -> AxonInputError:
        return AxonInputError(f"Fiber bundle '{self.name}': {message}")

    def _validate_name(self) -> None:
        if not isinstance(self.name, str) or not self.name:
            raise AxonInputError(
                f"Fiber bundle name must be a non-empty string, got {self.name!r}."
            )
        if "/" in self.name:
            raise self._error(
                "name must not contain '/', because it is used as HDF5 group name."
            )

    def _validate_streamlines(self) -> None:
        streamlines = [np.asarray(streamline) for streamline in self.streamlines]
        for index, streamline in enumerate(streamlines):
            if streamline.ndim != 2 or streamline.shape[1] != 3:
                raise self._error(
                    f"fiber at position {index} must have shape (n, 3), "
                    f"got {streamline.shape}."
                )
            if streamline.shape[0] < 2:
                raise self._error(
                    f"fiber at position {index} has {streamline.shape[0]} point(s), "
                    "at least 2 are required."
                )
            if streamline.dtype.kind not in "iuf":
                raise self._error(
                    f"fiber at position {index} must contain real numbers, "
                    f"got data type {streamline.dtype}."
                )
            if not np.all(np.isfinite(streamline)):
                raise self._error(
                    f"fiber at position {index} contains NaN or infinite coordinates."
                )
        self.streamlines = streamlines

    def _validate_ids(self) -> None:
        ids = np.asarray(self.ids)
        if ids.ndim != 1:
            raise self._error(f"ids must be one-dimensional, got shape {ids.shape}.")
        if len(ids) != len(self.streamlines):
            raise self._error(
                f"got {len(ids)} ids for {len(self.streamlines)} fibers, "
                "one id per fiber is required."
            )
        if ids.dtype.kind == "f":
            if not np.all(np.isfinite(ids)) or not np.all(ids == np.round(ids)):
                raise self._error("ids must be whole numbers.")
            ids = ids.astype(np.int64)
        elif ids.dtype.kind not in "iu":
            raise self._error(f"ids must be integers, got data type {ids.dtype}.")
        unique_ids, counts = np.unique(ids, return_counts=True)
        if np.any(counts > 1):
            duplicates = unique_ids[counts > 1]
            shown = ", ".join(str(i) for i in duplicates[:5])
            more = " ..." if len(duplicates) > 5 else ""
            raise self._error(
                f"ids must be unique, duplicated: {shown}{more}. "
                "Results are mapped back to fibers by id."
            )
        self.ids = ids

    def _validate_orig_count(self) -> None:
        count = self.orig_count
        if isinstance(count, bool) or not isinstance(count, numbers.Integral):
            raise self._error(f"orig_count must be an integer, got {count!r}.")
        count = int(count)
        if count < len(self.streamlines):
            raise self._error(
                f"orig_count ({count}) is smaller than the number of fibers "
                f"({len(self.streamlines)})."
            )
        self.orig_count = count


def read_leaddbs_fibers(
    path: str | Path, names: str | Sequence[str] | None = None
) -> list[FiberBundle]:
    """Read fibers from a MATLAB file in the Lead-DBS format.

    Both MATLAB v7.3 (HDF5-based) files and older MAT-files are supported.
    A file holds either a single pathway (variables ``fibers``, ``idx``,
    ...) or, as written by Lead-DBS for Multi-Tract connectomes, one struct
    per pathway with these fields. The format is described in the
    documentation page *Axon models*, section *Fiber input files*.

    Parameters
    ----------
    path : str or pathlib.Path
        Path to the MAT-file.
    names : str or sequence of str, optional
        Single-pathway file: the name to give the pathway (one name).
        Defaults to the file name without extension.
        Multi-pathway file: the pathways (struct names) to read, in the
        order they are returned. Defaults to all pathways in the file.

    Returns
    -------
    list of FiberBundle
        One validated bundle per pathway.

    Raises
    ------
    FileNotFoundError
        If the file does not exist.
    AxonInputError
        If the file cannot be read as MAT-file, a requested pathway is
        missing, or the content violates the format. The message names the
        file, the pathway and the field.

    Notes
    -----
    The fibers are split into individual fibers by ``idx`` (number of
    points per fiber), as in Lead-DBS. The fourth column of ``fibers``
    must be constant within each fiber and is used as fiber id. A fifth
    column (original connectome id, written by Lead-DBS) is ignored,
    because Lead-DBS restores it itself when mapping results back.

    Examples
    --------
    >>> bundles = read_leaddbs_fibers("MyConnectome/data1.mat")  # doctest: +SKIP
    >>> [bundle.name for bundle in bundles]  # doctest: +SKIP
    ['data1']
    """
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"Fiber file not found: {path}")
    if isinstance(names, str):
        names = [names]

    variables = _load_mat_file(path)

    if "fibers" in variables and not isinstance(variables["fibers"], dict):
        return [_read_single_pathway(path, variables, names)]
    return _read_multiple_pathways(path, variables, names)


def _read_single_pathway(
    path: Path, variables: dict, names: Sequence[str] | None
) -> FiberBundle:
    if names is None:
        name = path.stem
    elif len(names) == 1:
        name = names[0]
    else:
        raise AxonInputError(
            f"{path}: file contains a single pathway, but {len(names)} names "
            f"were given: {list(names)}."
        )
    return _bundle_from_fields(variables, name, source=str(path))


def _read_multiple_pathways(
    path: Path, variables: dict, names: Sequence[str] | None
) -> list[FiberBundle]:
    pathways = {
        key: value for key, value in variables.items() if isinstance(value, dict)
    }
    if not pathways:
        raise AxonInputError(
            f"{path}: no fibers found. Expected either a variable 'fibers' "
            "(single pathway) or one struct per pathway with a field 'fibers'."
        )
    if names is None:
        names = list(pathways)
    missing = [name for name in names if name not in pathways]
    if missing:
        raise AxonInputError(
            f"{path}: pathway(s) {missing} not found. "
            f"Available pathways: {list(pathways)}."
        )
    return [
        _bundle_from_fields(pathways[name], name, source=f"{path} [{name}]")
        for name in names
    ]


def _bundle_from_fields(fields: dict, name: str, source: str) -> FiberBundle:
    """Validate the Lead-DBS fields of one pathway and create its bundle."""
    voxmm = fields.get("voxmm")
    if voxmm is not None and str(voxmm).strip().lower() != "mm":
        raise AxonInputError(
            f"{source}: 'voxmm' is {voxmm!r}, but fiber coordinates must be "
            "given in mm ('mm'). Convert voxel coordinates to mm first."
        )

    fibers = fields.get("fibers")
    idx = fields.get("idx")
    if fibers is None:
        raise AxonInputError(f"{source}: required field 'fibers' is missing.")
    if idx is None:
        raise AxonInputError(
            f"{source}: required field 'idx' (number of points per fiber) is missing."
        )
    fibers = np.asarray(fibers)
    idx = np.asarray(idx)

    if fibers.size == 0 or idx.size == 0:
        if fibers.size != 0 or idx.size != 0:
            raise AxonInputError(
                f"{source}: 'fibers' and 'idx' must either both be empty "
                f"or both be non-empty, got {fibers.size} and {idx.size} elements."
            )
        _logger.info(f"{source}: pathway contains no fibers.")
        orig_count = _read_orig_count(fields, default=0, source=source)
        return FiberBundle(name, [], np.empty(0, dtype=np.int64), orig_count)

    fibers = _check_fibers_array(fibers, source)
    idx = _check_idx(idx, n_points=fibers.shape[0], source=source)

    ends = np.cumsum(idx)
    starts = ends - idx
    point_ids = fibers[:, 3]
    ids = point_ids[starts]
    inconsistent = np.flatnonzero(np.repeat(ids, idx) != point_ids)
    if inconsistent.size > 0:
        fiber_position = int(np.searchsorted(ends, inconsistent[0], side="right"))
        raise AxonInputError(
            f"{source}: the id column (4th column of 'fibers') changes within "
            f"fiber at position {fiber_position}. Each fiber, as defined by "
            "'idx', must have a single id."
        )

    streamlines = np.split(fibers[:, :3], ends[:-1])
    orig_count = _read_orig_count(fields, default=None, source=source)
    if orig_count is None:
        orig_count = len(idx)
        _logger.warning(
            f"{source}: 'origNum' is missing, percentages of activated fibers "
            f"will refer to the {orig_count} fibers in this file."
        )
    try:
        return FiberBundle(name, streamlines, ids, orig_count)
    except AxonInputError as err:
        raise AxonInputError(f"{source}: {err}") from err


def _check_fibers_array(fibers: np.ndarray, source: str) -> np.ndarray:
    if fibers.ndim != 2 or fibers.shape[1] not in (4, 5):
        hint = ""
        if fibers.ndim == 2 and fibers.shape[0] in (4, 5):
            hint = (
                " The array seems to be transposed. MATLAB stores arrays "
                "column-major; files written from Python with h5py must "
                "store 'fibers' with shape (4 or 5, n_points)."
            )
        raise AxonInputError(
            f"{source}: 'fibers' must have shape (n_points, 4) or "
            f"(n_points, 5), got {fibers.shape}.{hint}"
        )
    if fibers.dtype.kind not in "iuf":
        raise AxonInputError(
            f"{source}: 'fibers' must contain real numbers, "
            f"got data type {fibers.dtype}."
        )
    return fibers


def _check_idx(idx: np.ndarray, n_points: int, source: str) -> np.ndarray:
    if idx.ndim > 2 or (idx.ndim == 2 and 1 not in idx.shape):
        raise AxonInputError(f"{source}: 'idx' must be a vector, got {idx.shape}.")
    idx = idx.ravel()
    if idx.dtype.kind not in "iuf" or not np.all(np.isfinite(idx)):
        raise AxonInputError(f"{source}: 'idx' must contain finite numbers.")
    if not np.all(idx == np.round(idx)) or np.any(idx < 1):
        raise AxonInputError(f"{source}: 'idx' must contain positive whole numbers.")
    idx = idx.astype(np.int64)
    if idx.sum() != n_points:
        raise AxonInputError(
            f"{source}: sum of 'idx' ({idx.sum()}) does not match the number "
            f"of points in 'fibers' ({n_points})."
        )
    return idx


def _read_orig_count(fields: dict, default: int | None, source: str) -> int | None:
    value = fields.get("origNum")
    if value is None or np.asarray(value).size == 0:
        return default
    value = np.asarray(value)
    if value.size != 1 or value.dtype.kind not in "iuf":
        raise AxonInputError(f"{source}: 'origNum' must be a single number.")
    value = value.item()
    if value != round(value):
        raise AxonInputError(f"{source}: 'origNum' must be a whole number.")
    return int(value)


def _load_mat_file(path: Path) -> dict:
    """Load a MAT-file into nested dictionaries.

    Structs become dictionaries, character arrays become strings, numeric
    arrays keep MATLAB's (row, column) orientation and empty arrays become
    arrays of size zero. Other content (cells, objects) becomes ``None``.
    """
    if h5py.is_hdf5(path):
        with h5py.File(path, "r") as file:
            return {
                key: _h5_value(file[key]) for key in file if not key.startswith("#")
            }
    try:
        raw = scipy.io.loadmat(
            path, squeeze_me=False, struct_as_record=False, chars_as_strings=True
        )
    except (MatReadError, ValueError, NotImplementedError, TypeError) as err:
        raise AxonInputError(f"{path}: cannot be read as MAT-file ({err}).") from err
    return {
        key: _mat_value(value) for key, value in raw.items() if not key.startswith("__")
    }


def _h5_value(node):
    """Convert an entry of a MATLAB v7.3 file."""
    if isinstance(node, h5py.Group):
        return {key: _h5_value(node[key]) for key in node if not key.startswith("#")}
    matlab_class = node.attrs.get("MATLAB_class", b"")
    if isinstance(matlab_class, bytes):
        matlab_class = matlab_class.decode()
    if node.attrs.get("MATLAB_empty", 0):
        return np.empty((0, 0))
    data = np.asarray(node[()])
    if data.dtype.kind == "O":
        # cell arrays and other references are not part of the fiber format
        return None
    if matlab_class == "char":
        return "".join(chr(code) for code in data.T.ravel())
    # MATLAB writes column-major, h5py reads row-major
    return data.T


def _mat_value(value):
    """Convert an entry of a MATLAB v5/v7 file read by scipy."""
    if isinstance(value, mat_struct):
        return {field: _mat_value(getattr(value, field)) for field in value._fieldnames}
    if isinstance(value, np.ndarray):
        if value.dtype.kind == "O":
            if value.size == 1 and isinstance(value.item(), mat_struct):
                return _mat_value(value.item())
            return None
        if value.dtype.kind == "U":
            return "".join(value.ravel())
    return value
