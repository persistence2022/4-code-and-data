# Publication style for the quantitative figures

The 24 publication-numbered MATLAB sources cover Figs. 2–7 and Figs. S1–S18. The other drawings have separate editable sources. Figure S8 already contains panel (f). No slide editor is required to reproduce the MATLAB figures.

## Visual conventions

The figures use Times New Roman at a nominal width of 174 mm. Panel identifiers are bold 11-point lowercase letters in parentheses at the upper left. The main ink is #17354A. Teal #00777C identifies the spatial check J and the a11 design when each is contrasted with its counterpart. Burnt orange #B74211 identifies the endpoint check R and the a10 design in these comparisons. The comparisons of a11 against a10 and a01 in Fig. 6 use two separate contrast colors. Secondary lines use slate #455F70. Additional categorical colors and the continuous scales are retained where they encode other quantities.

Axes use 0.70-point rules and most reference lines use 0.80-point rules. The primary response curves generally use 1.20-point rules. For foreground and background curves drawn over one another, different weights keep the curves visible. Individual legends are inside the plotting area where space permits or beside the panel number where an interior legend would obscure the data. The nine panels of Fig. S16 each have a separate legend.

## Reproduction

The supplied native figures already contain the publication style. To export these figures again, follow the instructions in README.txt. To apply the styling routine after editing a publication-numbered source with the same MATLAB structure, open MATLAB R2024b on Windows with Times New Roman installed. From the Data and Code directory run the following commands.

~~~matlab
addpath(fullfile(pwd,'figure_export'))
sourceRoot = fullfile(pwd,'Figures');
raw = tempname;
style_vectors(sourceRoot,raw)
verify_vectors(sourceRoot,raw)
disp(raw)
~~~

The optional third argument of style_vectors is a string array of figure stems, for example ["Fig05","FigS16"]. Use an empty output directory. The routine never writes to the input files. The verification function expects both sets to contain all 24 MATLAB files. It compares panel identifiers, axis limits, major tick coordinates and the numeric properties of the plotted objects. Color changes to uniformly filled bars do not affect their values.

Follow the two Python postprocessing commands in README.txt separately for the Main and Supplementary folders under the new raw directory. Use separate new destinations for the processed files. Take PDF, SVG and FIG from each processed folder and the finalized EMF from its corresponding raw folder. The finalized PDF files contain embedded fonts and the SVG exports use glyph outlines. The supplied conversion scripts replace raster color strips with vector bands. The native FIG files retain the editable text, data and axes.
