"""Conjugate-gradient major-cycle support for :func:`casatasks.tclean`.

CASA image data is always read and written one channel and Taylor-term plane at
a time.  ``cgstorage`` controls only the six persistent CG state arrays:
``memory`` keeps them in NumPy arrays, ``disk`` keeps them in temporary
disk-backed arrays, and ``auto`` selects between those backends from the
estimated state size and host memory.  Temporary disk state is removed when
the CG run finishes.
"""

import os
import tempfile
import time
from contextlib import contextmanager

import numpy

from casatasks import casalog
from casatools import image


_CG_STATE_ARRAY_COUNT = 6
_MAX_AUTO_MEMORY_BYTES = 2 * 1024**3
_AUTO_MEMORY_FRACTION = 0.125


def _log_duration(label, started, preposition="for"):
    casalog.post(
        "***Time {} {}: {:.2f} sec".format(
            preposition, label, time.time() - started
        ),
        "INFO3",
        "task_tclean",
    )


def _validated_relaxation(value):
    # Keep the validation and messages from the original task_tclean CG code.
    CG_relaxation = 1.0
    if isinstance(value, (int, float)):
        if value <= 1.0 and value >= 0:
            CG_relaxation = value
        else:
            casalog.post(
                "Relaxation outside of allowed parameter range, use 1 instead",
                "INFO3",
                "task_tclean",
            )
    else:
        casalog.post(
            "Relaxation parameter invlaid, use 1 instead",
            "INFO3",
            "task_tclean",
        )
    return CG_relaxation


class _ImagePlanes:
    """Read and write CASA images one channel and Taylor term at a time."""

    def __init__(self, imagename, nterms, multiterm):
        self.imagename = imagename
        self.nterms = nterms if multiterm else 1
        self.multiterm = multiterm
        self._tools = {}
        shape = self._shape("residual", 0)
        if len(shape) != 4:
            raise RuntimeError(
                "CG major cycles require four-dimensional CASA images; "
                "{} has shape {}".format(self._path("residual", 0), shape)
            )
        self.image_shape = tuple(shape)
        self.nchan = shape[3]
        self.plane_shape = tuple(shape[:3])

        for term in range(1, self.nterms):
            term_shape = self._shape("residual", term)
            if tuple(term_shape) != self.image_shape:
                raise RuntimeError(
                    "CG Taylor-term image shapes differ: {} != {}".format(
                        tuple(term_shape), self.image_shape
                    )
                )

    def _path(self, kind, term):
        suffix = ".tt{}".format(term) if self.multiterm else ""
        return "{}.{}{}".format(self.imagename, kind, suffix)

    def _shape(self, kind, term):
        tool = image()
        try:
            tool.open(self._path(kind, term))
            return tool.shape()
        finally:
            tool.done()

    def read(self, kind, term, channel):
        tool = self._tool(kind, term)
        blc = [0, 0, 0, channel]
        trc = [
            self.image_shape[0] - 1,
            self.image_shape[1] - 1,
            self.image_shape[2] - 1,
            channel,
        ]
        return tool.getchunk(blc=blc, trc=trc)[..., 0]

    def write(self, kind, term, channel, pixels):
        tool = self._tool(kind, term)
        tool.putchunk(pixels[..., numpy.newaxis], blc=[0, 0, 0, channel])

    def _tool(self, kind, term):
        key = (kind, term)
        if key not in self._tools:
            tool = image()
            tool.open(self._path(kind, term))
            self._tools[key] = tool
        return self._tools[key]

    def close(self):
        """Release image locks before CASA minor and major cycles."""
        for tool in self._tools.values():
            tool.done()
        self._tools.clear()


class _DiskBackedState:
    """CG work arrays stored as memory maps, indexed by term and channel.

    State layout is ``(Taylor term, channel, x, y, polarization)``.  A normal
    (non-MT-MFS) image has one Taylor term.  This is the only material layout
    change from the original in-task implementation; the leading indices let
    the algorithm load and process one image plane at a time.
    """

    _NAMES = (
        "CG_residual_old",
        "CG_residual_backup",
        "CG_model_old",
        "CG_pk",
        "CG_Bpk",
        "CG_thetak",
    )

    def __init__(self, directory, shape, dtype):
        self.arrays = {}
        for name in self._NAMES:
            path = os.path.join(directory, name + ".npy")
            array = numpy.lib.format.open_memmap(
                path, mode="w+", dtype=dtype, shape=shape
            )
            array[:] = 0
            self.arrays[name] = array

    def __getitem__(self, name):
        return self.arrays[name]

    def flush(self):
        for array in self.arrays.values():
            array.flush()


class _InMemoryState:
    """CG work arrays retained entirely in process memory."""

    def __init__(self, shape, dtype):
        self.arrays = {
            name: numpy.zeros(shape, dtype=dtype)
            for name in _DiskBackedState._NAMES
        }

    def __getitem__(self, name):
        return self.arrays[name]

    def flush(self):
        pass


def estimate_cg_state_bytes(shape, dtype):
    """Return the bytes required by the six persistent CG state arrays."""
    elements = int(numpy.prod(shape, dtype=numpy.int64))
    return _CG_STATE_ARRAY_COUNT * elements * numpy.dtype(dtype).itemsize


def _physical_memory_bytes():
    """Return physical RAM when reported by the host, otherwise ``None``."""
    try:
        return os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES")
    except (AttributeError, OSError, ValueError):
        return None


def select_cg_storage(storage, state_bytes, physical_memory=None):
    """Resolve the requested CG state-storage backend.

    ``memory`` and ``disk`` force in-memory and temporary disk-backed arrays,
    respectively.  ``auto`` selects memory only when the estimated six-array
    state fits within the smaller of 2 GiB and 12.5 percent of physical RAM;
    otherwise it selects disk.  When physical RAM cannot be determined, the
    2-GiB limit is used.
    """
    if storage in ("memory", "disk"):
        return storage
    if storage != "auto":
        raise ValueError(
            "cgstorage must be 'auto', 'memory', or 'disk'; got {!r}".format(
                storage
            )
        )

    if physical_memory is None:
        physical_memory = _physical_memory_bytes()
    memory_budget = _MAX_AUTO_MEMORY_BYTES
    if physical_memory is not None:
        memory_budget = min(
            memory_budget, int(physical_memory * _AUTO_MEMORY_FRACTION)
        )
    return "memory" if state_bytes <= memory_budget else "disk"


@contextmanager
def _cg_state(storage, shape, dtype):
    """Provide CG state in memory or an automatically removed temp directory."""
    if storage == "memory":
        yield _InMemoryState(shape, dtype)
        return
    with tempfile.TemporaryDirectory(prefix="casa-cg-") as temp_directory:
        yield _DiskBackedState(temp_directory, shape, dtype)


def run_conjugate_gradient_major_cycles(
    imager,
    imagename,
    nterms,
    multiterm,
    relaxation,
    fullsummary,
    storage="auto",
    convert_taylor_terms_to_cube=False,
):
    """Run the original tclean CG algorithm with channel-bounded image access.

    The CG equations, variable names, comments, and operation order below are
    intentionally kept close to the former inline implementation.  Plane I/O
    and state allocation are the two abstractions needed to support large
    images without retaining every CG array in memory.

    The ``storage`` argument corresponds to the public ``cgstorage`` parameter:
    ``memory`` retains all six CG state arrays in RAM; ``disk`` stores them in
    temporary NumPy memory-mapped files that are removed after the run; and
    ``auto`` uses memory only when their estimated size fits within the smaller
    of 2 GiB and 12.5 percent of physical RAM.  CASA model and residual images
    are accessed one channel and Taylor-term plane at a time in every mode, so
    the selected backend does not change the CG calculations or results.
    """

    CG_relaxation = _validated_relaxation(relaxation)
    planes = _ImagePlanes(imagename, nterms, multiterm)

    t0 = time.time()
    isit = imager.hasConverged()
    imager.updateMask()
    # if((type(usemask)==str) and ('auto' in usemask)):
    #    isit = imager.hasConverged()
    isit = imager.hasConverged()
    _log_duration("update mask", t0, "to")
    if isit:
        planes.close()
        return imager.getSummary(fullsummary)

    state_shape = (planes.nterms, planes.nchan) + planes.plane_shape
    sample = planes.read("residual", 0, 0)

    # The previous MT-MFS implementation assembled its term axis with
    # numpy.zeros(), so it performed the CG arithmetic in float64.  Preserve
    # that behavior to avoid changing convergence or output values.
    state_dtype = numpy.float64 if multiterm else sample.dtype
    state_bytes = estimate_cg_state_bytes(state_shape, state_dtype)
    selected_storage = select_cg_storage(storage, state_bytes)
    casalog.post(
        "CG state requires approximately {:.2f} GiB; using {} storage "
        "(cgstorage={!r})".format(
            state_bytes / 1024**3,
            selected_storage,
            storage,
        ),
        "INFO",
        "task_tclean",
    )

    with _cg_state(selected_storage, state_shape, state_dtype) as state:
        # Read in the old residual (before minor loop).  For MT-MFS this is
        # equivalent to building the old array from tt0, tt1, tt2, ... .
        for term in range(planes.nterms):
            for channel in range(planes.nchan):
                CG_residual_old = planes.read("residual", term, channel)
                state["CG_residual_old"][term, channel] = CG_residual_old
                # First beta update is zero.
                state["CG_residual_backup"][term, channel] = CG_residual_old
        planes.close()

        CG_count = 0
        while not isit:
            t0 = time.time()

            ### sometimes after automasking it does not do anything
            doneMinor = imager.runMinorCycle()
            _log_duration("minor cycle", t0)

            for term in range(planes.nterms):
                for channel in range(planes.nchan):
                    index = (term, channel)

                    # Get the model (z_k in CG notation).
                    CG_model = planes.read("model", term, channel)
                    CG_residual_old = state["CG_residual_old"][index]

                    # CG notation: r_{k+1}^T z_{k+1}
                    CG_nominator = numpy.sum(
                        CG_residual_old.conj() * CG_model, axis=(0, 1)
                    )

                    if CG_count > 0:
                        # Compute beta.
                        # CG notation: r_k^T z_k
                        CG_denominator = numpy.sum(
                            state["CG_residual_backup"][index].conj()
                            * state["CG_model_old"][index],
                            axis=(0, 1),
                        )
                        # We use Polak-Ribiere here since the minor loop is
                        # only an approximate solution.
                        # CG notation: r_k^T z_{k+1}
                        CG_nominator_nonlinear = numpy.sum(
                            state["CG_residual_backup"][index].conj()
                            * CG_model,
                            axis=(0, 1),
                        )
                        with numpy.errstate(divide="ignore", invalid="ignore"):
                            CG_beta = numpy.nan_to_num(
                                (CG_nominator - CG_nominator_nonlinear)
                                / CG_denominator
                            )
                    else:
                        CG_beta = numpy.zeros(
                            CG_nominator.shape, dtype=CG_nominator.dtype
                        )

                    # Update search direction.
                    CG_pk = CG_beta * state["CG_pk"][index] + CG_model
                    state["CG_pk"][index] = CG_pk

                    # Get the right hand side r_k.
                    CG_residual = planes.read("residual", term, channel)

                    # Compute alpha: B*p_{k+1} = B*z_k + beta B*p_k
                    # = r_{k+1} - r_k + beta B*p_k.
                    CG_Bpk = (
                        CG_residual_old
                        - CG_residual
                        + CG_beta * state["CG_Bpk"][index]
                    )
                    state["CG_Bpk"][index] = CG_Bpk

                    # alpha = (r_k^T z_k) / (p_k^T B p_k)
                    CG_denominator = numpy.sum(
                        CG_Bpk.conj() * CG_pk, axis=(0, 1)
                    )
                    with numpy.errstate(divide="ignore", invalid="ignore"):
                        CG_alpha = CG_relaxation * (
                            numpy.nan_to_num(CG_nominator / CG_denominator) - 1.0
                        ) + 1.0

                    # Update the final model theta_k.
                    CG_thetak = (
                        CG_alpha * CG_pk + state["CG_thetak"][index]
                    )
                    state["CG_thetak"][index] = CG_thetak

                    # We need the residual before regridding and minor loop
                    # later again to compute beta, so save it here.
                    # We need the model (z_k) before regridding and minor loop
                    # later again to compute beta, so save it here.
                    state["CG_model_old"][index] = CG_model
                    state["CG_residual_backup"][index] = CG_residual_old

                    # Put the current model theta_k into the right place such
                    # that major loop selects the right startmodel.
                    planes.write("model", term, channel, CG_thetak)

            planes.close()
            if convert_taylor_terms_to_cube:
                # For specmode=mvc we need to copy thetak also in the cube.
                imager.tt2cube()

            # Run major loop iteration (gradient step).
            t0 = time.time()
            if doneMinor:
                imager.runMajorCycle()
            _log_duration("major cycle", t0)

            t1 = time.time()
            imager.updateMask()
            _log_duration("update mask", t1, "to")
            isit = imager.hasConverged() or (not doneMinor)

            if not isit:
                # If not ended, we need to prepare for the next round.
                # Note, currently theta_k is stored in '.model', as it should
                # be. Put an empty model into model, such that next minor loop
                # starts empty. Note, we are collecting the full image in
                # theta_k.
                for term in range(planes.nterms):
                    for channel in range(planes.nchan):
                        index = (term, channel)
                        planes.write(
                            "model",
                            term,
                            channel,
                            numpy.zeros(planes.plane_shape, dtype=state_dtype),
                        )
                        # Save residual before rerunning the minor loop,
                        # necessary for calculation of alpha and beta.
                        state["CG_residual_old"][index] = planes.read(
                            "residual", term, channel
                        )
                planes.close()
                CG_count += 1
                state.flush()

        planes.close()
        # Get summary from iterbot.
        return imager.getSummary(fullsummary)
