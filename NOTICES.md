# Sources and distribution notes

Prepared as an eSim project contribution under the accompanying GPL version 3 text. Keep eSim/FOSSEE notices with reused sources. New fit parameters and project circuits are original project work; no manufacturer SPICE model is copied. eSim remains a separate dependency.

IRFP240 curve provenance: [Vishay document 91210](https://www.vishay.com/docs/91210/irfp240.pdf), revision C, 24 January 2021, recorded PDF SHA-256 019797caf3d992f27d8c533999ba781494cc0a21d3f7fd08200c9a1fb8e0212d. Numeric CSVs are attributed manual curve digitization, with documented uncertainty and R3 data roles. The datasheet PDF and raster page images are not bundled.

[ngspice 47](https://ngspice.sourceforge.io/) supplies the native VDMOS equations. Obtain its official binaries/source separately and retain its own license/notices. Simulator executables, eSim installers, account caches and private VM credentials are excluded from this package. NumPy, Matplotlib, Qt, KiCad and eSim remain external dependencies with their own licenses.

The candidate package is not a manufacturer-certified model. Publication and upstream acceptance remain separate delivery steps. Full historical raw evidence is retained locally; compact catalogue entries point to original records by hash and do not substitute for their full data.
