# ICE-3210: Antenna Engineering Sessional

Antenna programs built from the course syllabus: fundamental parameters, dipole and loop patterns, linear arrays, pattern multiplication, free-space link budget and microstrip patch design.

These are written from the syllabus topics. They are not my original lab questions, which I no longer have.

## Contents

`python/antenna_lab.py` covers:

- Directivity and half-power beamwidth by numerical integration: Hertzian dipole 1.50 (1.76 dBi), half-wave dipole 1.64 (2.15 dBi), both matching theory
- Uniform linear arrays: directivity equal to N for half-wavelength spacing, beam steering to 60 degrees, grating lobes at 1.0 wavelength spacing, first side lobe at -12.8 dB for 8 elements
- Pattern multiplication for 8 half-wave dipoles (9.2 dBi)
- Friis link budget at 2.4 GHz over 1 km (free-space loss 100 dB, received power -52 dBm)
- Rectangular microstrip patch on FR-4: 38.04 mm by 29.44 mm at 2.4 GHz

Outputs: `results/antenna_output.txt` and `results/antenna_lab.png` (polar patterns and the link budget curve).

## Run

```bash
pip install numpy matplotlib
python python/antenna_lab.py
```

## Notes and limitations

- The rule of thumb HPBW of about 102 degrees divided by N is only close for larger arrays (13 degrees against 12.8 for N = 8, but 60 against 51 for N = 2).
- The patch design uses the transmission-line model. It has not been checked against an electromagnetic simulator or a measurement, and the final resonance line only checks that the design equations are consistent with each other.
- Array elements are isotropic except in the pattern multiplication example. Mutual coupling is ignored.
- Smart antennas, reflector antennas and antenna measurement from the syllabus are not covered.
