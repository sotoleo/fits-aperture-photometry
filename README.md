# fits-aperture-photometry

A little aperture photometry demo. Grabs a real image of the star cluster M67,
finds the stars, and measures how bright each one is. Built to play with the
Astropy / photutils stack.

![M67 field with detected sources](output/m67_apertures.png)

## Run it

```bash
pip install -r requirements.txt
python aperture_photometry.py
```

Outputs land in `./output/` (annotated image + a CSV of source positions and
fluxes). The sample FITS file downloads itself on first run.
