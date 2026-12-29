# -*- coding: utf-8 -*-

import numpy as np
from numpy.typing import ArrayLike

from astropy.io.fits import BinTableHDU, Header, ImageHDU
from astropy.wcs import WCS

from ..optics import ImagePlane
from ..optics.image_plane_utils import (
    add_imagehdu_to_imagehdu,
    sky_wcs_from_det_wcs,
)
from ..utils import (
    get_logger,
    from_currsys,
    stringify_dict,
    zeros_from_header,
    real_colname,
)


logger = get_logger(__name__)


class Detector:
    def __init__(self, header, cmds=None, **kwargs):
        self._hdu = ImageHDU(header=header, data=zeros_from_header(header))
        self.meta = {}
        self.meta.update(header)
        self.meta.update(kwargs)
        self.cmds = cmds

    def extract_from(self, image_plane, spline_order=1, reset=True):
        """Extract HDU from ImagePlane object and add to internal HDU."""
        if reset:
            self.reset()
        if not isinstance(image_plane, ImagePlane):
            raise ValueError("image_plane must be an ImagePlane object, "
                             f"but is: {type(image_plane)}")

        self._hdu = add_imagehdu_to_imagehdu(
            image_plane.hdu, self.hdu, spline_order, wcs_suffix="D")

        # HACK: to get sky WCS from image plane into detector...
        if self._hdu.header["NAXIS"] == 3:
            sky_wcs = WCS(image_plane.hdu)
            # HACK: hardcode force back to celestial, this isn't great but will
            #       have to do for now
            sky_wcs.wcs.ctype = ["RA---TAN", "DEC--TAN", "WAVE"]
            self.header.update(sky_wcs.to_header())

    def reset(self):
        """Reset internal HDU data to all-zeros-array."""
        # The detector might have been converted to integers by the
        # Quantization effect, so it is not possible to use zeros_like.
        self._hdu.data = np.zeros(self._hdu.data.shape)

    @property
    def hdu(self):
        """Return internal HDU."""
        metadata = stringify_dict(self.meta, fits_safe=True)
        if isinstance(self._hdu, BinTableHDU):
            # MOSAIC can replace the image with a table. Keep detector metadata
            # without copying image dimensions or constructing a sky WCS.
            header = Header(metadata)
            header.strip()
            self._hdu.header.update(header)
            return self._hdu

        self._hdu.header.update(metadata)

        pixel_scale = from_currsys("!INST.pixel_scale", self.cmds)
        plate_scale = from_currsys("!INST.plate_scale", self.cmds)
        if (pixel_scale == 0 or plate_scale == 0
                or self._hdu.header["NAXIS"] == 3):
            logger.warning("Could not create sky WCS.")
        else:
            sky_wcs, _ = sky_wcs_from_det_wcs(
                WCS(self._hdu.header, key="D"), pixel_scale, plate_scale)
            self._hdu.header.update(sky_wcs.to_header())

        return self._hdu

    @property
    def det_id(self) -> int | None:
        """Return detector ID.

        Avoid calling it just "id", because ``id(self)`` is something else.

        If not found in `self.meta`, return None.
        """
        if key := real_colname("id", self.meta):
            return self.meta[key]
        return None

    @property
    def header(self):
        """Return header from internal HDU."""
        return self._hdu.header

    @property
    def data(self):
        """Return data from internal HDU."""
        return self._hdu.data

    @data.setter
    def data(self, data: ArrayLike):
        self._hdu.data = data

    @property
    def image(self):
        """Return data from internal HDU."""
        return self.data

    def __str__(self) -> str:
        if self.det_id is not None:
            return f"Detector {self.det_id:>2d}"
        return "Detector"
