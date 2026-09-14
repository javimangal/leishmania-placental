
[![Article DOI](https://img.shields.io/badge/DOI-10.1371%2Fjournal.pntd.0014367-%23006B3C?label=PLOS%20NTD&link=https%3A%2F%2Fdoi.org%2F10.1371%2Fjournal.pntd.0014367)](https://doi.org/10.1371/journal.pntd.0014367) [![Dataverse](https://img.shields.io/badge/Dataverse%20DOI-10.7910/DVN/AWNKPA-red)](https://dataverse.harvard.edu/dataset.xhtml?persistentId=doi:10.7910/DVN/AWNKPA) [![Preprint DOI](https://img.shields.io/badge/preprint_DOI-10.64898%2F2026.05.11.26352970-%23000080?label=medRxiv&link=https%3A%2F%2Fdoi.org%2F10.64898%2F2026.05.11.26352970)](https://doi.org/10.64898/2026.05.11.26352970)

# Placentas from healthy women living in a cutaneous leishmaniasis endemic region in Mexico harbor *Leishmania mexicana* parasites: Potential implications for pregnancy and neonatal outcomes

This repository contains the source code for the manuscript entitled *Placentas from healthy women living in a cutaneous leishmaniasis endemic region in Mexico harbor* Leishmania mexicana *parasites: Potential implications for pregnancy and neonatal outcomes*, as well as the associated R code and documentation for the statistical analyses and results. The objective of this study was to investigate the presence of *Leishmania* parasites in human placentas from women with no clinical signs of leishmaniasis living in a highly endemic zone of Tabasco, Mexico, and to explore potential associations with perinatal outcomes.

## How to use

The suggested use of this repository starts with making sure that R and RStudio are installed in your computer:

1. Install [R and RStudio](https://posit.co/download/rstudio-desktop/) on your computer if you haven't done so.
2. [Clone this repository](https://docs.github.com/en/repositories/creating-and-managing-repositories/cloning-a-repository). If you do not know how to do this, [you can follow these instructions](https://docs.github.com/en/desktop/overview/getting-started-with-github-desktop). Alternatively, you can download the ZIP file, unpack it, and place it in a folder in your computer.
3. You should now have all these files in your computer with an identical folder structure (described in the following section).
4. In the main directory, open the file named ***leishmania-placental.Rproj*** in RStudio.
5. You can navigate through the folders on the right-bottom panel of RStudio. Open the **R** folder. You should now see a series of files ending with ***.qmd***.
6. Open one of the .qmd files. You can run every chunk of code sequentially to reproduce the analyses. Make sure to respect the order, and if something fails, I recommend starting from the beginning. If you don't know how to run a chunk of code, you can [imitate what this person is doing](https://youtu.be/RPF6gGyeJmg?feature=shared&t=30). If you get a message saying "Access denied", switch from *Visual* to *Source* mode using the Ctrl+Shift+F4 command.
7. Please note that scripts are meant to be sourced into the flow of analyses in the main .qmd files. You may encounter problems if you attempt to run the scripts independently.

If you are not able to follow the prior steps, you may also consider reviewing the [PDF report](docs/reports) documenting the analyses.

The following .qmd files document the analysis code, by directly incorporating the code in the document or by sourcing R scripts into the analyses. I recommend reviewing them in the following order:

- [Main statistical analysis](R/Leish_Placenta_Analysis.qmd). Link to the report: [PDF](docs/reports/Leish_Placenta_Analysis.pdf)
- [Geographic distribution analysis](R/Leish_Placenta_Geography.qmd). Link to the report: [PDF](docs/reports/Leish_Placenta_Geography.pdf)

Although I have made significant efforts to ensure reproducibility of this project, I encourage you to [contact me](mailto:j.mancillagalindo@uu.nl) or post a request in this repository in case you encounter any issues.

## Manuscript

The source code for the manuscript, final figures and tables, and bibliography files are available in the [docs/manuscript](docs/manuscript) directory.

## Project Structure

The project structure distinguishes three kinds of folders:
- read-only (RO): not edited by either code or researcher
- human-writeable (HW): edited by the researcher only
- project-generated (PG): folders generated when running the code; these folders can be deleted or emptied and will be completely reconstituted as the project is run

```
.
├── .gitignore
├── CITATION.cff
├── LICENSE
├── README.md
├── leishmania-placental.Rproj
├── data                  <- All project data files, hidden by default.
│   ├── processed         <- The final, canonical data sets for modeling. (PG)
│   ├── raw               <- The original, immutable data. (RO)
│   └── temp              <- Intermediate data that has been transformed. (PG)
├── docs                  <- Documentation for users (HW)
│   ├── manuscript        <- Manuscript source, docx, pdf. (HW)
│   │   └── images        <- Manuscript images to be sourced into other formats. (PG)
│   ├── reports           <- Project reports, pdf. (HW)
├── results
│   ├── output_figures    <- Figures for the manuscript or reports (PG)
│   └── output_tables     <- Output tables for the manuscript (PG)
└── R                     <- Source code for this project, in Quarto Markdown files (.qmd) (HW)
    ├── scripts           <- Scripts sourced in main R Markdown documents (PG)
    └── sessions          <- Text files with information of R sessions (PG)
```

## AI Disclosure

Parts of the code and documentation in this project were developed with the assistance of Claude (Anthropic), a large language model, which was used to support code writing, documentation drafting, and project organisation.

## Citation

If you use this repository, please cite the published manuscript as:

Armijos RX, Berger BA, González Ayala A, et al. Placentas from healthy women living in a cutaneous leishmaniasis endemic region in Mexico harbor *Leishmania mexicana* parasites: Potential implications for pregnancy and neonatal outcomes. *PLoS Neglected Tropical Diseases*. 2026;20(9):e0014367. doi: [10.1371/journal.pntd.0014367](https://doi.org/10.1371/journal.pntd.0014367)

For the GitHub repository itself, please credit: Mancilla-Galindo J, Galindo-Sevilla N, Fernández-Urrutia LA. <https://github.com/javimangal/leishmania-placental>

### Data Availability

The dataset supporting this study is publicly available at Harvard Dataverse:

Galindo-Sevilla N, Fernández Urrutia LA, Mancilla Galindo J, Armijos R, Weigel MM. Replication Data for: Placentas from healthy women living in a cutaneous leishmaniasis endemic region in Mexico harbor *Leishmania mexicana* parasites: Potential implications for pregnancy and neonatal outcomes. Harvard Dataverse; 2026. <https://doi.org/10.7910/DVN/AWNKPA>

## License

This project is licensed under the terms of the [MIT License](/LICENSE).

This project structure repository is adapted from the [Utrecht University simple R project template](https://github.com/UtrechtUniversity/simple-r-project), which builds upon the [Good Enough Project](https://github.com/bvreede/good-enough-project) Cookiecutter template by Barbara Vreede (2019).