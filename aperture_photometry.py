from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # headless
import matplotlib.pyplot as plt
import numpy as np
import photutils
from astropy.io import fits
from astropy.stats import sigma_clipped_stats
from astropy.table import Table
from astropy.visualization import ImageNormalize, LogStretch, ZScaleInterval
from astropy.wcs import WCS
from photutils.aperture import (
    ApertureStats,
    CircularAnnulus,
    CircularAperture,
    aperture_photometry,
)
from photutils.detection import DAOStarFinder

# use the standardized column names to silence deprication warnings
photutils.future_column_names = True

HERE = Path(__file__).resolve().parent
DATA_DIR = HERE / "data"
OUT_DIR = HERE / "output"
FITS_PATH = DATA_DIR / "m67_dss.fits"

# detection / photometry knobs (pixels)
FWHM = 3.0  # typical stellar FWHM
DETECT_NSIGMA = 8.0  # threshold in sigma
APER_R = 6.0  # source aperture radius
ANN_RIN = 9.0  # background annulus inner radius
ANN_ROUT = 13.0  # background annulus outer radius


def get_fits_file() -> Path:
    if FITS_PATH.exists():
        return FITS_PATH

    import warnings

    from photutils.datasets import load_star_image

    DATA_DIR.mkdir(exist_ok=True)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")  # loader is deprecated
        hdu = load_star_image()
    hdu.writeto(FITS_PATH, overwrite=True)
    return FITS_PATH


def inspect(path: Path):
    print(f"FITS file: {path.name}")

    with fits.open(path) as hdul:
        hdul.info()
        # skip the empty primary HDU
        sci = next(h for h in hdul if h.data is not None)
        header = sci.header
        data = sci.data.astype(float)

    print("\nSelected header cards:")
    for key in (
        "OBJECT",
        "OBJCTRA",
        "OBJCTDEC",
        "NAXIS1",
        "NAXIS2",
        "BITPIX",
        "DATE-OBS",
        "EXPOSURE",
        "TELESCOP",
        "DATAMIN",
        "DATAMAX",
    ):
        if key in header:
            print(f"  {key:9s}= {header[key]!r:<24}  / {header.comments[key]}")

    print(f"\nImage array: shape={data.shape}, dtype read as {data.dtype}")
    print(f"Pixel value range: {np.nanmin(data):.0f} .. {np.nanmax(data):.0f}")
    return data, header


def find_and_measure(data: np.ndarray) -> Table:
    # robust background estimate
    mean, median, std = sigma_clipped_stats(
        data, sigma=3.0
    )  # use sigma-clipped to ignore stars
    print(f"\nBackground:  mean={mean:.1f}  median={median:.1f}  std={std:.1f}")

    # find stars above threshold
    finder = DAOStarFinder(fwhm=FWHM, threshold=DETECT_NSIGMA * std)
    sources = finder(data - median)
    if sources is None:
        raise RuntimeError("No sources detected at current DETECT_NSIGMA.")
    print(f"DAOStarFinder found {len(sources)} sources.")

    positions = np.transpose((sources["x_centroid"], sources["y_centroid"]))

    # aperture + sky annulus
    apertures = CircularAperture(positions, r=APER_R)
    annulus = CircularAnnulus(positions, r_in=ANN_RIN, r_out=ANN_ROUT)

    phot = aperture_photometry(data, apertures)
    sky = ApertureStats(data, annulus)  # median sky per source
    bkg_per_pix = sky.median
    bkg_total = bkg_per_pix * apertures.area
    net_flux = phot["aperture_sum"] - bkg_total

    results = Table()
    results["id"] = np.arange(1, len(sources) + 1)
    results["x"] = np.round(sources["x_centroid"], 2)
    results["y"] = np.round(sources["y_centroid"], 2)
    results["sky_per_pix"] = np.round(bkg_per_pix, 1)
    results["net_flux"] = np.round(net_flux, 1)
    results["snr_peak"] = np.round(sources["peak"] / std, 1)

    results.sort("net_flux", reverse=True)
    return results, positions, apertures, annulus, median


def display(data, results, header):
    OUT_DIR.mkdir(exist_ok=True)

    # ZScale picks sensible black/white cuts
    norm = ImageNormalize(data, interval=ZScaleInterval(), stretch=LogStretch())
    obj = header.get("OBJECT", "").strip()

    fig, ax = plt.subplots(figsize=(8, 8))

    im = ax.imshow(data, origin="lower", cmap="gray", norm=norm)
    ax.set_title(f"{obj}  (DSS)  -  {len(results)} sources detected")

    # highlight + label the 10 brightest detections
    for row in results[:10]:
        ax.add_patch(
            plt.Circle((row["x"], row["y"]), APER_R, fill=False, color="red", lw=1.4)
        )
        ax.annotate(
            str(row["id"]),
            (row["x"], row["y"]),
            color="red",
            fontsize=9,
            xytext=(7, 7),
            textcoords="offset points",
        )

    ax.set_xlabel("x (pixels)")
    ax.set_ylabel("y (pixels)")
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label="counts (log)")
    fig.tight_layout()

    out_png = OUT_DIR / "m67_apertures.png"
    fig.savefig(out_png, dpi=130)
    print(f"\nSaved figure -> {out_png.relative_to(HERE)}")
    return out_png


def pixel_to_sky(header, results):
    wcs = WCS(header)
    if not wcs.has_celestial:
        print("\n(No celestial WCS in header)")
        return

    brightest = results[0]
    sky = wcs.pixel_to_world(brightest["x"], brightest["y"])
    print("\nWCS brightest source pixel:sky location:")
    print(f"  pixel (x={brightest['x']}, y={brightest['y']})")
    print(f"  RA/Dec = {sky.to_string('hmsdms')}  ({sky.frame.name})")


def main():
    path = get_fits_file()
    data, header = inspect(path)
    results, positions, apertures, annulus, median = find_and_measure(data)

    print("\nTop 15 sources by net aperture flux:")
    results[:15].pprint(max_lines=-1, max_width=-1)

    csv_path = OUT_DIR
    csv_path.mkdir(exist_ok=True)
    results.write(csv_path / "sources.csv", overwrite=True)
    print(f"\nFull source table ({len(results)} rows) -> output/sources.csv")

    display(data, results, header)
    pixel_to_sky(header, results)


if __name__ == "__main__":
    main()
