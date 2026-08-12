"""Conjugate-gradient major-cycle support for :func:`casatasks.tclean`.

Image data is read one spectral plane at a time for both storage backends.
The selected backend controls whether persistent CG state is held in NumPy
arrays or temporary disk-backed arrays.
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


def _log_duration(label, started):
    casalog.post(
        "***Time for {}: {:.2f} sec".format(label, time.time() - started),
        "INFO3",
        "task_tclean",
    )


def _validated_relaxation(value):
    if isinstance(value, (int, float)) and 0.0 <= value <= 1.0:
        return value
    casalog.post(
        "Invalid CG relaxation; using 1.0 instead",
        "INFO3",
        "task_tclean",
    )
    return 1.0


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
    """CG work arrays stored as memory maps, indexed by term and channel."""

    _NAMES = (
        "residual_old",
        "residual_backup",
        "model_old",
        "pk",
        "Bpk",
        "thetak",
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
    """Resolve ``auto`` to ``memory`` or ``disk`` for the estimated state."""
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
    """Run CG major cycles with channel-bounded image access."""

    relaxation = _validated_relaxation(relaxation)
    planes = _ImagePlanes(imagename, nterms, multiterm)

    started = time.time()
    converged = imager.hasConverged()
    imager.updateMask()
    converged = imager.hasConverged()
    _log_duration("update mask", started)
    if converged:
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
        for term in range(planes.nterms):
            for channel in range(planes.nchan):
                residual = planes.read("residual", term, channel)
                state["residual_old"][term, channel] = residual
                state["residual_backup"][term, channel] = residual
        planes.close()

        cg_count = 0
        while not converged:
            started = time.time()
            done_minor = imager.runMinorCycle()
            _log_duration("minor cycle", started)

            for term in range(planes.nterms):
                for channel in range(planes.nchan):
                    index = (term, channel)

                    # Get the model z_k produced by the minor cycle.  For
                    # MT-MFS this reads the matching Taylor-term plane.
                    z_k = planes.read("model", term, channel)
                    residual_old = state["residual_old"][index]

                    # r_{k+1}^T z_{k+1}, evaluated independently for each
                    # polarization, channel, and Taylor term.
                    numerator = numpy.sum(
                        residual_old.conj() * z_k, axis=(0, 1)
                    )

                    if cg_count > 0:
                        # Compute beta with the Polak-Ribiere formula.  This
                        # nonlinear form is used because the minor cycle gives
                        # only an approximate solution:
                        #
                        # beta = (r_{k+1}^T z_{k+1} - r_k^T z_{k+1})
                        #        / (r_k^T z_k)
                        denominator = numpy.sum(
                            state["residual_backup"][index].conj()
                            * state["model_old"][index],
                            axis=(0, 1),
                        )
                        nonlinear_numerator = numpy.sum(
                            state["residual_backup"][index].conj() * z_k,
                            axis=(0, 1),
                        )
                        with numpy.errstate(divide="ignore", invalid="ignore"):
                            beta = numpy.nan_to_num(
                                (numerator - nonlinear_numerator) / denominator
                            )
                    else:
                        # The first CG update has no previous search direction.
                        beta = numpy.zeros(numerator.shape, dtype=numerator.dtype)

                    # Update the CG search direction: p_{k+1} = z_k + beta p_k.
                    pk = beta * state["pk"][index] + z_k
                    state["pk"][index] = pk

                    # Get the current right-hand side (residual) r_k.
                    residual = planes.read("residual", term, channel)

                    # Apply the normal operator B to the updated search
                    # direction without an explicit convolution:
                    #
                    # B p_{k+1} = B z_k + beta B p_k
                    #             = r_{k+1} - r_k + beta B p_k
                    Bpk = (
                        residual_old
                        - residual
                        + beta * state["Bpk"][index]
                    )
                    state["Bpk"][index] = Bpk

                    # alpha = (r_k^T z_k) / (p_k^T B p_k), followed by the
                    # user-selected relaxation of the CG step size.
                    denominator = numpy.sum(
                        Bpk.conj() * pk, axis=(0, 1)
                    )
                    with numpy.errstate(divide="ignore", invalid="ignore"):
                        alpha = relaxation * (
                            numpy.nan_to_num(numerator / denominator) - 1.0
                        ) + 1.0

                    # Accumulate the final model theta_k and preserve the
                    # quantities required by beta during the next iteration.
                    thetak = alpha * pk + state["thetak"][index]
                    state["thetak"][index] = thetak
                    state["model_old"][index] = z_k
                    state["residual_backup"][index] = residual_old

                    # Put theta_k in .model so the major cycle uses the
                    # accumulated CG solution as its start model.
                    planes.write("model", term, channel, thetak)

            planes.close()
            if convert_taylor_terms_to_cube:
                # specmode='mvc' also needs theta_k in the model cube.
                imager.tt2cube()

            # Run the major-loop gradient step.
            started = time.time()
            if done_minor:
                imager.runMajorCycle()
            _log_duration("major cycle", started)

            started = time.time()
            imager.updateMask()
            _log_duration("update mask", started)
            converged = imager.hasConverged() or not done_minor

            if not converged:
                # theta_k is retained in the disk-backed state.  Clear the
                # CASA model so the next minor cycle starts from zero, then
                # save the new residual needed to calculate alpha and beta.
                for term in range(planes.nterms):
                    for channel in range(planes.nchan):
                        index = (term, channel)
                        planes.write(
                            "model",
                            term,
                            channel,
                            numpy.zeros(planes.plane_shape, dtype=state_dtype),
                        )
                        state["residual_old"][index] = planes.read(
                            "residual", term, channel
                        )
                planes.close()
                cg_count += 1
                state.flush()

        planes.close()
        return imager.getSummary(fullsummary)
