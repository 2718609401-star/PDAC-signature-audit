# S1. Search provenance

The target interval was 1 January 2015 through 2 December 2026. The supplementary searches ran in December. Year filters in the recorded strings do not demonstrate enforcement of the exact final day.

## PubMed and Europe PMC

The 928 records in the first block are the hits of the widened PubMed search run on
11 December 2026 (the original resource-restricted string returned 477). The PubMed
string below is the earlier strategy with the resource clause removed; all other
terms, the 2015-2026 date range and the publication-type exclusions were unchanged.
Europe PMC was searched separately through its REST interface on 10-11 December 2026
using the query given below; it was used both for the combined first block and to
retrieve full texts. The target window was 1 January 2015 to 2 December 2026; the
year filter in the executed strings does not by itself enforce the exact final day.

```
PubMed (widened, 928 hits):
("pancreatic"[tiab] OR "pancreas"[tiab] OR "PDAC"[tiab] OR "PAAD"[tiab]
 OR "pancreatic ductal adenocarcinoma"[tiab])
AND
("prognostic signature"[tiab] OR "risk signature"[tiab] OR "gene signature"[tiab]
 OR "gene expression signature"[tiab] OR "prognostic gene signature"[tiab]
 OR "immune-related signature"[tiab] OR "lncRNA signature"[tiab]
 OR "prognostic model"[tiab])
AND 2015:2026[dp]
NOT ("Review"[pt] OR "Systematic Review"[pt] OR "Meta-Analysis"[pt]
     OR "Editorial"[pt] OR "Comment"[pt] OR "Letter"[pt]
     OR "Retraction of Publication"[pt])
```

```
Europe PMC REST (recorded in 02_scripts/sr_search_funnel.py):
(TITLE_ABS:"pancreatic" OR TITLE_ABS:"PDAC" OR TITLE_ABS:"pancreatic ductal adenocarcinoma")
AND (TITLE_ABS:"prognostic signature" OR TITLE_ABS:"prognostic model"
     OR TITLE_ABS:"risk score" OR TITLE_ABS:"gene signature" OR TITLE_ABS:"risk signature")
AND (TITLE_ABS:"survival" OR TITLE_ABS:"prognosis")
AND PUB_YEAR:[2015 TO 2026]

Endpoint: https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=<query>&format=json
An open-access-restricted variant (AND OPEN_ACCESS:y) was run for full-text retrieval.
```

## Web of Science Core Collection, 14 December 2026, 884 records

```
(TI=("pancreatic" OR "pancreas" OR "PDAC" OR "PAAD" OR "pancreatic ductal adenocarcinoma") OR AB=("pancreatic" OR "pancreas" OR "PDAC" OR "PAAD" OR "pancreatic ductal adenocarcinoma"))
AND
(TI=("prognostic signature" OR "risk signature" OR "gene signature" OR "gene expression signature" OR "prognostic gene signature" OR "immune-related signature" OR "lncRNA signature" OR "prognostic model") OR AB=("prognostic signature" OR "risk signature" OR "gene signature" OR "gene expression signature" OR "prognostic gene signature" OR "immune-related signature" OR "lncRNA signature" OR "prognostic model"))
AND PY=(2015-2026)
AND LA=(English)
```

## Embase, 14 December 2026, 1,216 records including 9 trial records

```
('pancreatic':ti,ab OR 'pancreas':ti,ab OR 'PDAC':ti,ab OR 'PAAD':ti,ab OR 'pancreatic ductal adenocarcinoma':ti,ab)
AND
('prognostic signature':ti,ab OR 'risk signature':ti,ab OR 'gene signature':ti,ab OR 'gene expression signature':ti,ab OR 'prognostic gene signature':ti,ab OR 'immune-related signature':ti,ab OR 'lncRNA signature':ti,ab OR 'prognostic model':ti,ab)
AND [2015-2026]/py
AND [english]/lim
```
