# Zenodo Upload Readiness — RA-ILD MR Analysis Bundle

## Status

- Analysis bundle assembled in `04_Reproducibility/` (78 files) and `08_Analysis_Results/` (13 files)
- `.zenodo.json` metadata: title, 3 creators with ORCID, CC-BY-4.0 licence, 15 related identifiers
- `MANIFEST_ZENODO.json`: 342-file manifest with SHA-256 and byte-size
- `SHA256SUMS_FINAL.txt`: deposition checksum index
- `ENVIRONMENT.md` / `ENVIRONMENT_LOCK.md` / `requirements.txt` / `environment.yml`: locked software versions
- `REPRODUCIBILITY.md`: A1-A16 minimal reproduction chain + full audit chain
- `RUN_MINIMAL.md`: minimal reproduction invocation record

## Upload Steps (author account required)

1. Sign in to https://zenodo.org with an author account
2. Click **Upload** → **New upload** → select `upload_type: software`
3. Drag the contents of `04_Reproducibility/` and `08_Analysis_Results/` into the upload
4. Paste the contents of `.zenodo.json` into the metadata form (title, creators, keywords, description, licence CC-BY-4.0, access_right open)
5. Confirm `related_identifiers` (15 entries) are retained
6. Click **Publish** → Zenodo issues a record DOI and concept DOI
7. The data DOI 10.5281/zenodo.7872791 (concept 10.5281/zenodo.6499387) is already cited in the manuscript Data Availability, Code Availability, Table 1 analysis-bundle row and Supplementary Methods. Do not invent an analysis-bundle DOI; after the author publishes this software deposit, record the assigned DOI in the internal submission record.

## Verification

Re-extract the manuscript text and confirm that the published data DOI and the repository-assigned analysis-bundle DOI statement are present, with no placeholder DOI string.
