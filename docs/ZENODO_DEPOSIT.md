# Data deposit for PTM-Detect

The code lives on GitHub at https://github.com/Ohi-Me/PTM-Detect. The data files are too large for
that repository and go to Zenodo as a separate record with its own DOI, the same arrangement used for
the RE-FUSED dataset (10.5281/zenodo.23301898).

Zenodo allows 50 GB per record, so both archives below fit in one record with room to spare.

## What is being deposited

| Archive | Size | Files | Contents |
|---|---|---|---|
| `PTM-Detect_Results_v1.1.zip` | 232,158,740 B (221 MB) | 171 | Every result file behind every number in the paper: the result records, the saved prediction arrays for all models and all seeds, the protein-cluster assignments that define the splits, the frozen candidate tables, the derived structural features, and the figure files. |
| `PTM-Detect_ESM2_Embeddings_v1.0.zip` | 2,313,212,624 B (2.21 GB) | 7 | The frozen ESM-2 650M residue embeddings for every candidate lysine and arginine, as float16 arrays with their index tables. Stored uncompressed, because float16 arrays do not compress. |

Total 2.43 GB.

Both archives unpack to a folder named `PTM-Detect/`, so that every file lands at the path the code
expects, next to a clone of the repository renamed `PTM-Detect`.

## Checksums

```
8e81dd783c364be5619eafd23cc458f7653d0648bcd5589eddd74d08d1a680d9  PTM-Detect_Results_v1.1.zip
136c7c5c48e96e7a67d210e492f2bcbfb26693b4d1555eff4558adcca102ba55  PTM-Detect_ESM2_Embeddings_v1.0.zip
```

Verify after download with `Get-FileHash -Algorithm SHA256 <file>` in PowerShell, or
`sha256sum -c CHECKSUMS_SHA256.txt` elsewhere.

## What is deliberately not deposited

- **Released checkpoints of other people's models** (OmniK, COMPASS-PTM, CLASPP, DeepMVP). These are
  theirs to distribute, not ours. The paper names the exact checkpoint of each, and each is available
  from its own authors.
- **The raw sequence and annotation downloads** (PeptideAtlas builds, the Swiss-Prot release,
  AlphaFold structures). These are public, versioned and citable at source, and copying them would
  only create a second copy that can drift from the original. The paper gives the build numbers,
  release dates and file sizes needed to fetch exactly what we used.
- **Software environments and caches.** The repository records the package versions instead.

## Metadata to enter on Zenodo

- **Upload type:** Dataset
- **Title:** PTM-Detect: evaluation controls for post-translational modification site predictors —
  result files, prediction arrays, candidate tables and sequence embeddings
- **Authors:** Kumar, Rohit (Dr. B. R. Ambedkar National Institute of Technology Jalandhar,
  ORCID 0009-0004-7936-9683); Bansal, Urvashi (ORCID 0000-0002-3395-9942); Arora Chouhan, Shefali
  (ORCID 0000-0002-8839-749X)
- **Description:** The complete result files for a study of what the evaluation protocol itself
  contributes to reported accuracy in post-translational modification site prediction. Includes the
  saved predictions of every model compared, the protein-cluster assignments that define the
  identity-disjoint splits, the frozen candidate tables at natural prevalence for lysine acetylation,
  lysine ubiquitination, lysine methylation and arginine methylation, and the frozen sequence
  embeddings. Everything needed to recompute every figure and every confidence interval in the
  accompanying paper without a graphics processor and without rerunning any external model.
- **Licence:** Creative Commons Attribution 4.0 International (CC BY 4.0), matching the data licence
  used for RE-FUSED.
- **Version:** 1.0.0
- **Language:** English
- **Keywords:** post-translational modification; benchmarking; evaluation; proteome informatics;
  mass spectrometry; peptide observability; lysine acetylation; ubiquitination
- **Related identifiers:** `https://github.com/Ohi-Me/PTM-Detect` — *is supplemented by* — Software.
  Add the paper's DOI as *is supplement to* once it is assigned.

## Steps

1. Download the two archives and `CHECKSUMS_SHA256.txt` to the laptop.
2. Check both hashes against the values above before uploading. If either differs, download again.
3. At https://zenodo.org, sign in and choose **New upload**.
4. Drag both `.zip` files in. A 2.2 GB upload over a home connection takes a while; leave the tab open.
5. Fill in the metadata exactly as listed above.
6. **Reserve the DOI** before publishing — the button sits beside the DOI field. This gives the DOI
   while the record is still a draft, so it can be written into the manuscript before submission.
7. The reserved DOI is **10.5281/zenodo.25341792**. It is already written into the manuscript's Data
   and Code Availability section, the repository README and `CITATION.cff`.
8. Publish. Publishing is final: files in a published record cannot be changed, only superseded by a
   new version, so check the metadata once more first.
9. Rebuild the Word and PDF files so the submitted manuscript carries the DOI.

## Upload in parts (2026-12-18)

A single 2.15 GB transfer failed repeatedly with `SSLEOFError` 40-80 MB in: the connection was reset
partway through. Zenodo cannot resume one large file, so the two archives are deposited as 40 MiB
parts instead:

    py -u split_for_zenodo.py      # checks each zip against CHECKSUMS_SHA256.txt, writes parts/
    py -u upload_zenodo_v5.py      # sends the parts; finished parts are skipped on a rerun

62 parts (6 for the results archive, 56 for the embeddings) plus `README_PARTS.txt` and
`PARTS_SHA256.txt`, 66 files with the two text files already on the draft, inside Zenodo's
100-file limit. `README_PARTS.txt` gives the join command and the expected SHA-256 of each
reassembled archive, which are the values in `CHECKSUMS_SHA256.txt`. The parts were checked to
rejoin to exactly the original bytes before upload.

## v1.1 of the results archive, 2026-12-20

`PTM-Detect_Results_v1.1.zip` replaces v1.0 on the same record, before publication. The differences:

- Added `results/audit/decomp_summary.json` (the §3.1 means, ratios and null closed forms, recomputed
  from the saved prediction arrays without rounding), `results/audit/claspp_ctrl.json` (§3.4) and
  `results/audit/clustercount.json` (Table 2).
- Replaced `results/audit/contamination_map.json` with a version that reports exposure under both
  definitions, as a training positive for the same modification and as a row in the training table
  with any label. The earlier fields are kept unchanged, so anything reading them still works.
- Replaced the figure files with the versions in the submitted manuscript.
- Removed a scratch file of run identifiers, and the absolute paths of the machine the analyses ran
  on from six text files. No result value changed.
