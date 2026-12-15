"""
What a DL3 file or the index files of a directory miss of the GADF specification
(https://gamma-astro-data-formats.readthedocs.io), for the tests of ``sst1mpipe.io.dl3``
"""
from pathlib import Path

from astropy.io import fits
from astropy.table import Table

#: HDU_TYPE and HDU_CLASS of the GADF specification
GADF_HDU_TYPES = {"events", "gti", "aeff", "psf", "edisp", "bkg", "rad_max"}
GADF_HDU_CLASSES = {"events", "gti", "aeff_2d", "aeff_3d", "edisp_2d", "psf_table", "psf_3gauss", "psf_king",
                    "bkg_2d", "bkg_3d", "rad_max_2d"}


#: mandatory columns and header keywords of the GADF specification per HDU (HDUCLAS1)
_MANDATORY = {
    "EVENTS": (["EVENT_ID", "TIME", "RA", "DEC", "ENERGY"],
               ["HDUCLASS", "HDUDOC", "HDUVERS", "HDUCLAS1", "OBS_ID", "TSTART", "TSTOP", "ONTIME", "LIVETIME",
                "DEADC", "OBS_MODE", "RA_PNT", "DEC_PNT", "EQUINOX", "RADECSYS", "ORIGIN", "TELESCOP", "INSTRUME",
                "CREATOR", "MJDREFI", "MJDREFF", "TIMEUNIT", "TIMESYS", "TIMEREF", "GEOLON", "GEOLAT", "ALTITUDE"]),
    "GTI": (["START", "STOP"], ["HDUCLASS", "HDUCLAS1", "MJDREFI", "MJDREFF", "TIMEUNIT", "TIMESYS", "TIMEREF"]),
    "POINTING": (["TIME", "RA_PNT", "DEC_PNT"],
                 ["HDUCLASS", "HDUCLAS1", "MJDREFI", "MJDREFF", "TIMEUNIT", "TIMESYS", "TIMEREF", "GEOLON",
                  "GEOLAT", "ALTITUDE"]),
}
_IRF_COLUMNS = {"AEFF_2D": ["ENERG_LO", "ENERG_HI", "THETA_LO", "THETA_HI", "EFFAREA"],
                "EDISP_2D": ["ENERG_LO", "ENERG_HI", "MIGRA_LO", "MIGRA_HI", "THETA_LO", "THETA_HI", "MATRIX"],
                "BKG_2D": ["ENERG_LO", "ENERG_HI", "THETA_LO", "THETA_HI", "BKG"],
                "RAD_MAX_2D": ["ENERG_LO", "ENERG_HI", "THETA_LO", "THETA_HI", "RAD_MAX"]}


def _check_hdu(hdu, columns, keywords):
    problems = [f"{hdu.name}: no column {name}" for name in columns if name not in hdu.columns.names]
    problems += [f"{hdu.name}: no keyword {key}" for key in keywords if key not in hdu.header]
    return problems


def check_dl3_file(path):
    """
    What a DL3 file misses of the GADF specification (mandatory columns and header keywords of
    ``EVENTS``, ``GTI``, ``POINTING``; point-like IRFs: ``HDUCLAS1-4``, columns, ``RAD_MAX_2D`` or the
    keyword ``RAD_MAX``; float64 times; ``DEADC`` in [0, 1])

    Returns
    -------
    list of str: the problems (empty: the file follows the specification)
    """
    problems = []
    with fits.open(path) as hdul:
        names = [hdu.name for hdu in hdul]
        for name in ("EVENTS", "GTI"):
            if name not in names:
                problems.append(f"no {name} HDU")
        for name, (columns, keywords) in _MANDATORY.items():
            if name in names:
                problems += _check_hdu(hdul[name], columns, keywords)
        for name, column in (("EVENTS", "TIME"), ("GTI", "START"), ("GTI", "STOP"), ("POINTING", "TIME")):
            if name in names and column in hdul[name].columns.names and hdul[name].columns[column].format != "D":
                problems.append(f"{name}: {column} is not float64")
        if "EVENTS" in names:
            header = hdul["EVENTS"].header
            if not 0 <= header.get("DEADC", -1) <= 1:
                problems.append("EVENTS: DEADC not in [0, 1]")
            if header.get("OBS_MODE") not in ("POINTING", "RASTER", "SLEW", "SCAN", "DRIFT"):
                problems.append(f"EVENTS: OBS_MODE {header.get('OBS_MODE')}")
        point_like, rad_max = False, False
        for hdu in hdul[1:]:
            header = hdu.header
            if header.get("HDUCLAS1") != "RESPONSE":
                continue
            problems += _check_hdu(hdu, _IRF_COLUMNS.get(header.get("HDUCLAS4"), []),
                                   ["HDUCLASS", "HDUDOC", "HDUVERS", "HDUCLAS2", "HDUCLAS3", "HDUCLAS4"])
            if header.get("HDUCLAS3") not in ("POINT-LIKE", "FULL-ENCLOSURE"):
                problems.append(f"{hdu.name}: HDUCLAS3 {header.get('HDUCLAS3')}")
            if header.get("HDUCLAS4", "").lower() not in GADF_HDU_CLASSES:
                problems.append(f"{hdu.name}: HDUCLAS4 {header.get('HDUCLAS4')}")
            point_like |= header.get("HDUCLAS3") == "POINT-LIKE"
            rad_max |= header.get("HDUCLAS4") == "RAD_MAX_2D" or "RAD_MAX" in header
        if point_like and not rad_max:
            problems.append("point-like IRFs without RAD_MAX_2D HDU nor RAD_MAX keyword")
    return problems


def check_index(directory):
    """
    What the index files of a directory miss of the GADF specification (``HDU_INDEX``: columns,
    ``HDU_TYPE`` and ``HDU_CLASS`` values, files; ``OBS_INDEX``: required columns; header keywords)

    Returns
    -------
    list of str: the problems (empty: the index files follow the specification)
    """
    directory = Path(directory)
    problems = []
    for file, extname, hduclas2, columns in (
        ("hdu-index.fits.gz", "HDU_INDEX", "HDU", ["OBS_ID", "HDU_TYPE", "HDU_CLASS", "FILE_DIR", "FILE_NAME", "HDU_NAME"]),
        ("obs-index.fits.gz", "OBS_INDEX", "OBS", ["OBS_ID", "OBS_MODE", "RA_PNT", "DEC_PNT", "TSTART", "TSTOP"]),
    ):
        path = directory / file
        if not path.is_file():
            problems.append(f"no {file}")
            continue
        with fits.open(path) as hdul:
            if extname not in hdul:
                problems.append(f"{file}: no HDU {extname}")
                continue
            hdu = hdul[extname]
            problems += _check_hdu(hdu, columns, ["HDUCLASS", "HDUDOC", "HDUVERS", "HDUCLAS1", "HDUCLAS2"])
            if hdu.header.get("HDUCLAS1") != "INDEX" or hdu.header.get("HDUCLAS2") != hduclas2:
                problems.append(f"{file}: HDUCLAS1/2 not INDEX/{hduclas2}")
            if extname == "HDU_INDEX":
                table = Table(hdu.data)
                for row in table:
                    if row["HDU_TYPE"] not in GADF_HDU_TYPES:
                        problems.append(f"{file}: HDU_TYPE {row['HDU_TYPE']}")
                    if row["HDU_CLASS"] not in GADF_HDU_CLASSES:
                        problems.append(f"{file}: HDU_CLASS {row['HDU_CLASS']}")
                    if not (directory / row["FILE_DIR"] / row["FILE_NAME"]).is_file():
                        problems.append(f"{file}: no file {row['FILE_DIR']}/{row['FILE_NAME']}")
    return problems
