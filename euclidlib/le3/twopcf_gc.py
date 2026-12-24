from __future__ import annotations

# Standard library imports
import os
from os import PathLike
from typing import TYPE_CHECKING

# Third-party imports
import fitsio  # type: ignore [import-not-found]
import numpy as np
from cosmolib.data import (
    TwoPointCorrelationCartesian,
    TwoPointCorrelationMultipoles,
    TwoPointCorrelationMultipolesCovariance,
    TwoPointCorrelationPolar,
)

# Local library imports
from .._util import writer
from ._common import (
    build_2d_correlation,
    check_input,
    get_cosmology_from_header,
    read_and_reshape_covariance_matrix,
    read_data_vectors,
)

if TYPE_CHECKING:
    try:
        from typing import TypeAlias
    except ImportError:
        from typing import TypeAlias

    _DictKey: TypeAlias = str | int | tuple["_DictKey", ...]


def twopoint_correlation_cartesian(
    path: str | PathLike[str], *redshifts: str
) -> dict[_DictKey, TwoPointCorrelationCartesian | None]:
    """
    Reads the 2-dimensional cartesian 2PCF from a LE3-format fits file and
    returns it as a cosmolib data structure.

    Parameters
    ----------
    path : str or PathLike
        Path to the input FITS file. If the string contains a `{}` placeholder,
        it will be formatted using the provided redshift labels.
    *redshifts: str
        Redshift labels used to format the input file name. Each value replaces
        the `{}` placeholder in `path`, generating one input file per redshift.
        If no labels are provided, `path` is assumed to be already complete.

    Returns
    -------
    results : dict[_DictKey, Optional[TwoPointCorrelationCartesian]]
        Dictionary containing the 2d cartesian 2PCF for each redshift bin pair.
        Keys are tuples of the form ``("SPE", "SPE", i, j)``. For diagonal
        pairs (``i == j``) the value is a `PowerSpectrumMultipoles` instance
        read from the corresponding FITS file, while off-diagonal entries are
        set to ``None``.
    """
    redshifts, nz = check_input(redshifts)
    results: dict[_DictKey, TwoPointCorrelationCartesian | None] = {}

    for i in range(nz):
        for j in range(nz):
            results[("SPE", "SPE", i, j)] = None

    for i, zlab in enumerate(redshifts):
        header, data = read_data_vectors(str(path).format(zlab), "CORRELATION")
        zeff, fiducial_cosmology = get_cosmology_from_header(header)

        scale_1d = data["SCALE_1D"]
        scale_2d = data["SCALE_2D"]
        xi = data["XI"]
        s_perp, s_para, correlation = build_2d_correlation(scale_1d, scale_2d, xi)

        results[("SPE", "SPE", i, i)] = TwoPointCorrelationCartesian(
            s_perp=s_perp,
            s_para=s_para,
            correlation=correlation,
            fiducial_cosmology=fiducial_cosmology,
            zeff=zeff,
        )

    return results


def twopoint_correlation_polar(
    path: str | PathLike[str], *redshifts: str
) -> dict[_DictKey, TwoPointCorrelationPolar | None]:
    """
    Reads the 2-dimensional polar 2PCF from a LE3-format fits file and
    returns it as a cosmolib data structure.

    Parameters
    ----------
    path : str or PathLike
        Path to the input FITS file. If the string contains a `{}` placeholder,
        it will be formatted using the provided redshift labels.
    *redshifts: str
        Redshift labels used to format the input file name. Each value replaces
        the `{}` placeholder in `path`, generating one input file per redshift.
        If no labels are provided, `path` is assumed to be already complete.

    Returns
    -------
    results : dict[_DictKey, Optional[TwoPointCorrelationPolar]]
        Dictionary containing the 2d polar 2PCF for each redshift bin pair.
        Keys are tuples of the form ``("SPE", "SPE", i, j)``. For diagonal
        pairs (``i == j``) the value is a `PowerSpectrumMultipoles` instance
        read from the corresponding FITS file, while off-diagonal entries are
        set to ``None``.
    """
    redshifts, nz = check_input(redshifts)
    results: dict[_DictKey, TwoPointCorrelationPolar | None] = {}

    for i in range(nz):
        for j in range(nz):
            results[("SPE", "SPE", i, j)] = None

    for i, zlab in enumerate(redshifts):
        header, data = read_data_vectors(str(path).format(zlab), "CORRELATION")
        zeff, fiducial_cosmology = get_cosmology_from_header(header)

        s_1d = data["SCALE_1D"]
        mu_1d = data["SCALE_2D"]
        correlation_1d = data["XI"]
        s, mu, correlation = build_2d_correlation(s_1d, mu_1d, correlation_1d)

        results[("SPE", "SPE", i, i)] = TwoPointCorrelationPolar(
            s=s,
            mu=mu,
            correlation=correlation,
            fiducial_cosmology=fiducial_cosmology,
            zeff=zeff,
        )

    return results


@writer(twopoint_correlation_polar)
def _(
    results: dict[_DictKey, TwoPointCorrelationPolar],
    path: str | PathLike[str],
    *redshifts: str,
) -> None:
    """
    Writes polar 2PCF from a cosmolib data structure to the LE3 FITS format.

    Parameters
    ----------
    results : dict
        Dictionary mapping keys in the euclidlib format ``("SPE", "SPE", i, j)``
        to cosmolib objects containing the data to write to FITS files.
    path : str or PathLike
        Path to the output FITS file. If the string contains a `{}` placeholder,
        it will be formatted using the provided redshift labels.
    *redshifts: str
        Redshift labels used to format the output file name. Each value replaces
        the `{}` placeholder in `path`, generating one output file per redshift.
        If no labels are provided, `path` is assumed to be already finalised.
    """
    dtype = [
        ("SCALE_1D", "f8"),
        ("SCALE_2D", "f8"),
        ("XI", "f8"),
    ]

    redshifts, _ = check_input(redshifts)

    for i, zlab in enumerate(redshifts):
        obj = results[("SPE", "SPE", i, i)]
        out_path = str(path).format(zlab)

        ns = len(obj.s)
        nmu = len(obj.mu)

        data = np.zeros(ns * nmu, dtype=dtype)
        S, MU = np.meshgrid(obj.s, obj.mu, indexing="ij")
        data["SCALE_1D"] = S.ravel()
        data["SCALE_2D"] = MU.ravel()
        data["XI"] = obj.correlation.ravel()

        header = [
            {"name": "COMMENT", "value": " "},
            {
                "name": "COMMENT",
                "value": "----------- TwoPointCorrelation HDU ----------",
            },
            {"name": "COMMENT", "value": " "},
            {"name": "TELESCOP", "value": "EUCLID  "},
            {"name": "INSTRUME", "value": "cloelib + euclidlib"},
            {"name": "RUNTYPE", "value": "AUTO    "},
            {"name": "TUNIT1", "value": "Center of the s bin [Mpc/h]"},
            {"name": "TUNIT2", "value": "Center of the mu bin"},
            {"name": "TUNIT3", "value": "Correlation function"},
            {"name": "COMMENT", "value": " "},
            {
                "name": "COMMENT",
                "value": "----------- Correlation parameters ----------",
            },
            {"name": "COMMENT", "value": " "},
            {"name": "STAT", "value": "TWO_DIM_POL"},
            # Z_EFF only if known
            *([{"name": "Z_EFF", "value": obj.zeff}] if obj.zeff is not None else []),
            {"name": "BIN1TYPE", "value": "LINEAR  "},
            {"name": "BIN1NUM", "value": ns},
            {"name": "BIN1MIN", "value": np.min(obj.s)},
            {"name": "BIN1MAX", "value": np.max(obj.s)},
            {"name": "BIN2TYPE", "value": "LINEAR  "},
            {"name": "BIN2NUM", "value": nmu},
            {"name": "BIN2MIN", "value": np.min(obj.mu)},
            {"name": "BIN2MAX", "value": np.max(obj.mu)},
            {"name": "COMMENT", "value": " "},
            {
                "name": "COMMENT",
                "value": "----------- COSMOLOGICAL PARAMETERS USED ----------",
            },
            {"name": "COMMENT", "value": " "},
        ]
        for key, value in obj.fiducial_cosmology.items():
            header.append({"name": key, "value": value})

        if os.path.exists(out_path):
            os.remove(out_path)
        with fitsio.FITS(out_path, "rw") as f:
            f.write(None, header={"EXTNAME": "PRIMARY"})
            f.write(data, header=header, extname="CORRELATION")


def twopoint_correlation_multipoles(
    path: str | PathLike[str], *redshifts: str
) -> dict[_DictKey, TwoPointCorrelationMultipoles]:
    """
    Reads the 2PCF Legendre multipoles from a LE3-format fits file and returns
    it as a cosmolib data structure.

    Parameters
    ----------
    path : str or PathLike
        Path to the input FITS file. If the string contains a `{}` placeholder,
        it will be formatted using the provided redshift labels.
    *redshifts: str
        Redshift labels used to format the input file name. Each value replaces
        the `{}` placeholder in `path`, generating one input file per redshift.
        If no labels are provided, `path` is assumed to be already complete.

    Returns
    -------
    results : dict[_DictKey, Optional[TwoPointCorrelationMultipoles]]
        Dictionary containing the 2PCF multipoles for each redshift bin pair.
        Keys are tuples of the form ``("SPE", "SPE", i, j)``. For diagonal
        pairs (``i == j``) the value is a `PowerSpectrumMultipoles` instance
        read from the corresponding FITS file, while off-diagonal entries are
        set to ``None``.
    """
    redshifts, nz = check_input(redshifts)
    results: dict[_DictKey, TwoPointCorrelationMultipoles | None] = {}

    for i in range(nz):
        for j in range(nz):
            results[("SPE", "SPE", i, j)] = None

    for i, zlab in enumerate(redshifts):
        header, data = read_data_vectors(str(path).format(zlab), "CORRELATION")
        zeff, fiducial_cosmology = get_cosmology_from_header(header)
        multipoles = np.array([data[f"XI{ell}"] for ell in range(5)])

        results[("SPE", "SPE", i, i)] = TwoPointCorrelationMultipoles(
            s=data["SCALE"],
            multipoles=multipoles,
            fiducial_cosmology=fiducial_cosmology,
            zeff=zeff,
        )

    return results


@writer(twopoint_correlation_multipoles)
def _(
    results: dict[_DictKey, TwoPointCorrelationMultipoles],
    path: str | PathLike[str],
    *redshifts: str,
) -> None:
    """
    Writes 2PCF Legendre multipoles from a cosmolib data structure to the LE3
    FITS format.

    Parameters
    ----------
    results : dict
        Dictionary mapping keys in the euclidlib format ``("SPE", "SPE", i, j)``
        to cosmolib objects containing the data to write to FITS files.
    path : str or PathLike
        Path to the output FITS file. If the string contains a `{}` placeholder,
        it will be formatted using the provided redshift labels.
    *redshifts: str
        Redshift labels used to format the output file name. Each value replaces
        the `{}` placeholder in `path`, generating one output file per redshift.
        If no labels are provided, `path` is assumed to be already finalised.
    """
    dtype = [
        ("SCALE", "f8"),
        ("XI0", "f8"),
        ("XI1", "f8"),
        ("XI2", "f8"),
        ("XI3", "f8"),
        ("XI4", "f8"),
    ]

    redshifts, _ = check_input(redshifts)

    for i, zlab in enumerate(redshifts):
        obj = results[("SPE", "SPE", i, i)]
        out_path = str(path).format(zlab)

        ns = len(obj.s)

        data = np.zeros(ns, dtype=dtype)
        data["SCALE"] = obj.s
        for ell in range(5):
            data[f"XI{ell}"] = obj.multipoles[ell]

        header = [
            {"name": "COMMENT", "value": " "},
            {
                "name": "COMMENT",
                "value": "----------- TwoPointCorrelation HDU ----------",
            },
            {"name": "COMMENT", "value": " "},
            {"name": "TELESCOP", "value": "EUCLID  "},
            {"name": "INSTRUME", "value": "cloelib + euclidlib"},
            {"name": "RUNTYPE", "value": "AUTO    "},
            {"name": "TUNIT1", "value": "Center of the s bin [Mpc/h]"},
            {"name": "TUNIT2", "value": "Multipole ell=0"},
            {"name": "TUNIT3", "value": "Multipole ell=1"},
            {"name": "TUNIT4", "value": "Multipole ell=2"},
            {"name": "TUNIT5", "value": "Multipole ell=3"},
            {"name": "TUNIT6", "value": "Multipole ell=4"},
            {"name": "COMMENT", "value": " "},
            {
                "name": "COMMENT",
                "value": "----------- Correlation parameters ----------",
            },
            {"name": "COMMENT", "value": " "},
            {"name": "STAT", "value": "MULTIPOLE"},
            # Z_EFF only if known
            *([{"name": "Z_EFF", "value": obj.zeff}] if obj.zeff is not None else []),
            {"name": "BIN1TYPE", "value": "LINEAR  "},
            {"name": "BIN1NUM", "value": ns},
            {"name": "BIN1MIN", "value": np.min(obj.s)},
            {"name": "BIN1MAX", "value": np.max(obj.s)},
            {"name": "COMMENT", "value": " "},
            {
                "name": "COMMENT",
                "value": "----------- COSMOLOGICAL PARAMETERS USED ----------",
            },
            {"name": "COMMENT", "value": " "},
        ]
        for key, value in obj.fiducial_cosmology.items():
            header.append({"name": key, "value": value})

        if os.path.exists(out_path):
            os.remove(out_path)
        with fitsio.FITS(out_path, "rw") as f:
            f.write(None, header={"EXTNAME": "PRIMARY"})
            f.write(data, header=header, extname="CORRELATION")


def twopoint_correlation_multipole_covariance(
    path: str | PathLike[str], *redshifts: str, include_BAO: bool = False
) -> dict[_DictKey, TwoPointCorrelationMultipolesCovariance | None]:
    """
    Reads the covariance matrix of the 2PCF Legendre multipoles from a
    LE3-format fits file and returns it as a cosmolib data structure.

    Parameters
    ----------
    path : str or PathLike
        Path to the input FITS file. If the string contains a `{}` placeholder,
        it will be formatted using the provided redshift labels.
    *redshifts: str
        Redshift labels used to format the input file name. Each value replaces
        the `{}` placeholder in `path`, generating one input file per redshift.
        If no labels are provided, `path` is assumed to be already complete.
    include_BAO: bool
        Flag to include or not auto-BAO and cross FS-BAO covariance.

    Returns
    -------
    results : dict[_DictKey, Optional[TwoPointCorrelationMultipolesCovariance]]
        Dictionary containing the covariance matrix of the 2PCF multipoles for
        each redshift bin pair. Keys are tuples of the form
        ``("SPE", "SPE", i, j)``. For diagonal pairs (``i == j``) the value is
        a `PowerSpectrumMultipoles` instance read from the corresponding FITS
        file, while off-diagonal entries are set to ``None``.
    """
    redshifts, nz = check_input(redshifts)
    results: dict[_DictKey, TwoPointCorrelationMultipolesCovariance | None] = {}

    for i in range(nz):
        for j in range(nz):
            results[("SPE", "SPE", i, j)] = None

    for i, zlab in enumerate(redshifts):
        s_values, covariance_blocks, zeff, _correction_factor = (
            read_and_reshape_covariance_matrix(
                path=str(path).format(zlab), type="CORRELATION", include_BAO=include_BAO
            )
        )

        results[("SPE", "SPE", i, i)] = TwoPointCorrelationMultipolesCovariance(
            s=s_values, covariance=covariance_blocks, zeff=zeff
        )

    return results
