# AUVA occupational accidents and employees by economic activity

**Source:** Allgemeine Unfallversicherungsanstalt (AUVA), *AUVA Arbeitsunfälle und Beschäftigte nach Branchen*, OpenData der Sozialversicherung.

- Dataset record: https://www.data.gv.at/datasets/06bf1afd-b3af-4f7a-aef4-33c3e5a18e2f?locale=de
- Archive: https://opendata.sozialversicherung.at/jd_auies_ew_besch.html
- Original download endpoint: https://opendata-files.sozialversicherung.at/arbeitsunfaelle/JD_AUieS_EW_Besch_v1.csv?q=now
- Dataset licence: [Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/).

`AUVA_original_data_2024.csv` is the original study snapshot recovered from the saved R application results, re-exported as semicolon-delimited CSV. The original acquisition date is not documented here. No observations were filtered or regrouped in this file. Do not replace it with the live download, which may change. MD5: `303ab0eadc32522a3c617db3d2a7301d`.

| Field | Meaning |
|---|---|
| Jahr | Calendar year |
| OENACE | Austrian economic activity division code |
| AnzahlArbeitsunfaelle | Recognized occupational accidents in the narrow sense (excluding commuting accidents) |
| AnzahlBeschaeftigte | Reported number of employees, used as exposure |

The file contains 89 records for 2024, 79,633 accidents and 3,272,801 employees. B05 has zero employees and zero accidents. Z00 has 3,589 accidents and 1,289 employees; the correspondence of numerator and exposure for this unknown activity category could not be verified. It is excluded from the main analysis, not on the basis of its residual size. The six-group design preserves the 87 remaining division-level rows.

**Grouping reference:** Eurostat (2014), *European system of accounts — ESA 2010*, p. 100, permitted aggregations of A*10. https://ec.europa.eu/eurostat/documents/3859598/5936561/KS-01-13-429-3A-C-EN.PDF.pdf/69e7e68c-661d-44dc-bef3-d0e560403722

The application script generates the group mappings and filtered datasets in `../outputs/data/`. Neither the original data provider nor Eurostat endorses this analysis.
