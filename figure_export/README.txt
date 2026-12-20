Publication artwork
===================

Use MATLAB R2024b on Windows with Times New Roman installed. The Figures directory in Data and Code contains editable PowerPoint artwork for Fig. 1, the graphical abstract and the decision diagram in Fig. S8(f). Its MATLAB FIG sources contain individual axes, curves, annotations and plotted data. FigS08.fig contains all six panels. The close correspondence between the PDFs and the editable art is best maintained by editing the native files before export.

Vector export from the supplied sources
----------------------------------------

In MATLAB with Data and Code as the current directory, run

    root = pwd;
    addpath(fullfile(root,'figure_export'));
    figures = fullfile(root,'Figures');
    dest = tempname;
    mkdir(dest)
    reexport_figures(fullfile(figures,'Main'),dest)
    reexport_figures(fullfile(figures,'Supplementary'),dest)
    disp(dest)

Use the displayed directory as INPUT below. Use a different, new directory for OUTPUT. In a terminal in Data and Code/figure_export, with the same Python installation as the study, run

    python -m pip install -r requirements.txt
    python -B finalize_pdf_svg.py --input "INPUT" --output "OUTPUT"
    python -B finalize_emf.py --input "INPUT"

Use only the fresh MATLAB exports as input to these steps. The first step replaces residual colour-bar raster strips by vector bands, embeds fonts and writes PDF, SVG, FIG and preview PNG files to OUTPUT. The SVG contains glyph outlines. The second step converts the EMF colour bars in INPUT in place. The figures retain their plotted coordinates. The PNG files are viewing aids. For the three PowerPoint diagrams, use the editable slide objects and export directly to PDF from PowerPoint.

Rebuilding from tables
----------------------

The supplied Figures directory uses publication numbers. The reconstruction programs and plot_data retain stable source keys. In particular, the programs write Fig05, Fig11, Fig12, Fig13 and Fig08 for publication figures 3, 5, 6, 7 and S17, respectively. Use Figure_key.csv in Data and Code to rename new exports. Do not overwrite the supplied sources.

From the same MATLAB session the following commands construct Figs. 3, 5, 6, 7, S11 and S12 directly from results. Use a separate folder to keep each set of native and printable sources.

    rebuild = tempname;
    quantitative_figures(root,rebuild)
    tower_figure(root,rebuild)
    moment_figure(root,rebuild)
    frontier_figure(root,rebuild)

The associated data are in results/rotations, results/combinations, results/ordered, results/structural_contrasts and results/towers. To regenerate the Fig. S17 grids and Fig. S6 budget counts from the field coefficients and timing rows, run the following in Data and Code/figure_export, replacing NEW_FOLDER with the name of a new directory.

    python -B figure_inputs.py --output "NEW_FOLDER"

To draw the flow in Fig. S8(f) on a blank 68 × 32 mm MATLAB axes object ax, run insert_branch(ax). The panel letter belongs to the full figure. All other numerical panels can be edited and exported directly from the corresponding FIG files. The data-to-source index is figure_data.csv in Data and Code.

The graphical abstract uses native PowerPoint objects. Its plotted series and model identifiers are listed in plot_data/Graphical_Abstract. The main workflow uses case 54 geometry. The illustrated additional sector and force–moment angles refer to the separate experiments described in Sections S9.1 and S9.2.
