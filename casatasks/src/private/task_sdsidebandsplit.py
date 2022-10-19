import os
from typing import Any, Dict, List, Union

from casatasks import casalog
from casatools import image, quanta, sidebandseparator

from . import sdutil

Quantity = Union[float, Dict[str, float], str]
PrimaryBeam = Dict[str, Quantity]


def compute_effective_beam(image_list: List[str]) -> PrimaryBeam:
    """Compute effective beam from input images.

    Parameters
    ----------
    image_list : List[str]
        List of input image names

    Returns
    -------
    PB
        Effective beam information (2D Gaussian)
    """
    for name in image_list:
        with sdutil.tool_manager(name, image) as ia:
            beam = ia.restoringbeam()
        if beam:
            break
    else:
        beam = {}

    return beam


def scale_beam(beam: PrimaryBeam, ref_imagename: str, refval: Quantity) -> PrimaryBeam:
    """Scale beam information using frequency.

    Parameters
    ----------
    beam : PB
        Reference beam information
    ref_imagename : str
        Reference image
    refval : Quantity
        Frequency for scaling

    Returns
    -------
    PB
        Scaled beam information
    """
    qa = quanta()
    frequency = qa.convert(qa.quantity(refval), 'Hz')['value']
    with sdutil.tool_manager(ref_imagename, image) as ia:
        cs = ia.coordsys()
        try:
            rest_frequency = cs.restfrequency()
            if rest_frequency:
                ref_frequency = qa.convert(rest_frequency, 'Hz')['value'][0]
            else:
                spectral_axis = cs.axiscoordinate('spectral')['pixel']
                refval = cs.referencevalue()['numeric'][spectral_axis][0]
                unit = cs.units()[spectral_axis]
                ref_frequency = qa.convert(qa.quantity(refval, unit), 'Hz')['value']
        finally:
            cs.done()

    scale_factor = ref_frequency / frequency
    scaled = {
        'major': qa.mul(beam['major'], scale_factor),
        'minor': qa.mul(beam['minor'], scale_factor),
        'positionangle': beam['positionangle'],
    }

    return scaled


def attach_beam_information(imagename: str, beam: PrimaryBeam):
    """Attach beam information to image.

    Parameters
    ----------
    imagename : str
        Name of the CASA image
    beam : PB
        Beam information (2D Gaussian)
    """
    with sdutil.tool_manager(imagename, image) as ia:
        ia.setrestoringbeam(beam=beam)


def check_beam(beam: Any) -> bool:
    """Check if beam is valid.

    Parameters
    ----------
    beam : Any
        beam information.

    Returns
    -------
    bool
        True if beam is valid. False otherwise.
    """
    required_keys = ['major', 'minor', 'positionangle']
    is_valid_beam = isinstance(beam, dict) and len(beam) == len(required_keys)
    for key in required_keys:
        is_valid_beam = is_valid_beam and (key in beam)

    return is_valid_beam


def set_beam(imagename_list: List[str], outprefix: str, getbothside: bool, imageband_frequency: Quantity):
    """Set beam information to output images.

    Parameters
    ----------
    imagename : List[str]
        List of input iamges.
    outprefix : str
        Prefix for output images.
    getbothside : bool
        Suppress image sidebands (False) or separate sidebands (True)
    imageband_frequency : Quantity
        Reference frequency for image sideband.
    """
    signal_image = outprefix.rstrip('/') + '.signalband'
    image_image = outprefix.rstrip('/') + '.imageband'
    effective_beam = compute_effective_beam(imagename_list)

    # set beam information only if beam is valid
    if not check_beam(effective_beam):
        casalog.post('No beam information in input images. Generating output images without beam.')
        return

    if os.path.exists(signal_image):
        attach_beam_information(signal_image, effective_beam)

    if getbothside and os.path.exists(image_image):
        scaled_beam = scale_beam(effective_beam, signal_image, imageband_frequency)
        attach_beam_information(image_image, scaled_beam)


@sdutil.sdtask_decorator
def sdsidebandsplit(imagename, outfile, overwrite, signalshift, imageshift,
                    getbothside, refchan, refval, useother, threshold):

    separator = sidebandseparator()
    try:
        separator.open(imagename)
        separator.setshift(signalshift, True)
        if len(imageshift) > 0:
            separator.setshift(imageshift, False)
        separator.setlimit(threshold)
        separator.setboth(getbothside)
        if getbothside:
            if refval == '':
                qrefval = -1.0
            else:
                myqa = quanta()
                qrefval = myqa.quantity(refval)
            separator.set_imageband_frequency(refchan, qrefval)
        separator.setsolveother(useother)
        separator.separate(outfile, overwrite)
    finally:
        separator.close()

    # set beam information to output images
    set_beam(imagename, outfile, getbothside, refval)
