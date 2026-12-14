# PathwaySpectra categorical palette provenance

The `color1`-`color10` sets are fixed categorical palettes for pathway
identities and other discrete classes. They suit stacked percentage bars,
composition summaries, lollipop views and legends. They do not encode an
ordered quantity, a signed effect or a continuous gradient.

## Sources

| Palette | Published figure anchor | Source colors | Extensions |
|---|---|---:|---:|
| color1 | PathwaySpectra native sequence | 50 | 0 |
| color2 | Immune Health Atlas, Nature 2025, Fig. 1d | 50 | 0 |
| color3 | Human skin spatial atlas, Nature Genetics 2026, Fig. 3a,b,e,f | 10 | 40 |
| color4 | Tabula Sapiens, Science 2022, Fig. 1 | 24 | 26 |
| color5 | Symphony pancreas, Nature Communications 2021, Fig. 4 | 11 | 39 |
| color6 | Symphony fetal liver, Nature Communications 2021, Fig. 5 | 27 | 23 |
| color7 | ScType, Nature Communications 2022, Fig. 4f | 7 | 43 |
| color8 | morphOMICs, Nature Neuroscience 2022, Fig. 1f | 7 | 43 |
| color9 | Spectra, Nature Biotechnology 2024, Fig. 1b | 10 | 40 |
| color10 | Kartha et al., Cell Genomics 2022, Fig. 2G | 17 | 33 |

`palette_catalog.csv` records paper, journal, year, DOI, figure and extraction
method. `palette_sources.csv` has one row for each of the 500 shipped
colors, including whether it is a native color, an exact source anchor or a
PathwaySpectra extension, plus the source anchor used for each extension.

Source colors from `color2`-`color6` were recovered from author code. Source
colors from `color7`-`color10` were extracted from the named publisher figure;
the provenance table distinguishes PDF, PNG and JPEG evidence. Kartha Fig. 2G
anchors are approximate JPEG bullet-center modal RGB values. No palette is
claimed to be an official journal palette.

Layouts should retain labels and other cues for category identity.
