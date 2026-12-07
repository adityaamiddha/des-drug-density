# Data sources

Every row of `drug_mass_matrix.csv` and `expansion_limits.csv` carries a `source_id`
(key into the table below) and a `source_location` (table, section or page within that
document). Never change a data value unless the change is traced to one of these documents.

| source_id | Issuer | Title | Document / PMA no. | Revision / date | Location used | URL | Used for |
|---|---|---|---|---|---|---|---|
| `FDA-P110019-S115` | U.S. Food and Drug Administration | Summary of Safety and Effectiveness Data (SSED), XIENCE Alpine / Sierra / Skypoint Everolimus Eluting Coronary Stent Systems | PMA P110019/S115 | 2021 | Drug-content table; post-dilation limits (**TODO: page numbers**) | https://www.accessdata.fda.gov/cdrh_docs/pdf11/P110019S115B.pdf | XIENCE masses, design families, post-dilation limits |
| `ABT-SIERRA-IFU` | Abbott Vascular | XIENCE Sierra Instructions for Use | **TODO: document no.** | **TODO: revision** | **TODO: table** | **TODO: URL** | XIENCE Sierra labeling (medium-family limit 5.50 mm) |
| `ABT-SKYPOINT-IFU` | Abbott Vascular | XIENCE Skypoint Instructions for Use | **TODO: document no.** | **TODO: revision** | **TODO: table** | **TODO: URL** | XIENCE Skypoint labeling (medium-family limit 5.75 mm); also lists 4.50/5.00 mm masses |
| `MDT-P160043-S058-IFU` | Medtronic | Resolute Onyx Zotarolimus-Eluting Coronary Stent System, Instructions for Use | PMA P160043/S058 | 2022 | Table 2-3 (drug content); Table 14-2 (expansion limits) | https://www.accessdata.fda.gov/cdrh_docs/pdf16/P160043S058D.pdf | ONYX masses, post-dilation limits |
| `MDT-FRONTIER-IFU` | Medtronic | Onyx Frontier Instructions for Use | **TODO: document no.** | **TODO: revision** | **TODO: table** | **TODO: URL** | Confirms drug content shared with Resolute Onyx |
| `FDA-P160043-S058-SSED` | U.S. Food and Drug Administration | Summary of Safety and Effectiveness Data, Resolute Onyx | PMA P160043/S058 | 2022 | **TODO: page** | https://www.accessdata.fda.gov/cdrh_docs/pdf16/P160043S058B.pdf | Crowns per revolution (6.5 / 8.5 / 9.5 / 10.5) |
| `BSC-P150003-S105-DFU` | Boston Scientific | SYNERGY XD Everolimus-Eluting Platinum Chromium Coronary Stent System, Directions for Use | PMA P150003/S105 | 2025 | Table 2.2 (drug content); Sec. 14.3.6 (expansion limits) | https://www.accessdata.fda.gov/cdrh_docs/pdf15/P150003S105C.pdf | SYNERGY masses, post-dilation limits |
| `BIO-453980-F-2025-08` | Biotronik AG | Orsiro Mission Sirolimus Eluting Coronary Stent System, Instructions for Use (U.S.) | Doc. 453980/F | 2025-08 | Drug table; Sec. 17 (expansion limits) | https://irc.teleflex.com/wp-content/uploads/2025/12/IFU-Orsiro-Mission-U.S.pdf | ORSIRO masses, post-dilation limits |

## Availability rules encoded in the matrix

* XIENCE: all 7 diameters x 8 lengths (56 rows).
* ONYX: 2.00 mm only at 8-30 mm; xl family (4.50, 5.00 mm) only at 12-30 mm (73 rows).
* SYNERGY: 2.25 mm has no 48 mm length; 4.50 and 5.00 mm have no 38 or 48 mm lengths (67 rows).
* ORSIRO: all 6 diameters x 9 lengths (54 rows).
* Total: 250 rows.

## Platform metadata (`platforms.csv`)

Coating coverage and nominal loading are taken from the same labeling documents.
XIENCE 100 ug/cm^2 = 1.0 ug/mm^2. SYNERGY loading is approximately 1 ug/mm^2 of total stent surface.

## Open items (TODO)

1. **TODO:** Document numbers, revisions, tables and URLs for the XIENCE Sierra, XIENCE Skypoint
   and Onyx Frontier instructions for use (`ABT-SIERRA-IFU`, `ABT-SKYPOINT-IFU`, `MDT-FRONTIER-IFU`).
2. **TODO: XIENCE Skypoint 4.50 / 5.00 mm drug masses are NOT included.** Skypoint is labeled at
   4.50 and 5.00 mm (lengths 12-33 mm), but their drug content is not in the FDA safety summary.
   If the Skypoint IFU drug table is obtained, add the rows (new family, lengths 12-33 mm, limit
   5.75 mm). This likely creates a new boundary 4.00 -> 4.50 mm; rerun all analyses and update
   the row counts and tests.
3. **TODO:** Page number in FDA SSED P160043/S058B for crowns per revolution.
4. **TODO:** Page numbers for the XIENCE drug-content table and post-dilation limits in P110019/S115B.
