# Recovered TCGA-SKCM query

The archived project script y46_fetch_full.py, its matching sample list and the original export were recovered. The 21 October 2026 project log and analysis report support the date. Local last-write times were 10:15:41 UTC for the sample file and 11:10:46 UTC for the matrix on that day. Filesystem timestamps are not authenticated HTTP timestamps. We lack a complete historical response log, raw JSON for each batch, an API build identifier and a versioned server snapshot. The historical downloader disabled TLS certificate checks, which limits transport provenance. The new checks retain certificate verification. See Table S21 for separate historical, frozen and contemporary evidence.

## Historical requests

Base https://www.cbioportal.org/api. Study skcm_tcga. Both identifiers below are skcm_tcga_rna_seq_v2_mrna. The current profile is continuous RNA Seq V2 RSEM expression. No clinical, sample-type or z-score filter was included.

1. GET /sample-lists/skcm_tcga_rna_seq_v2_mrna and take the array under sampleIds in returned order. The retained file is full_samples.json. It contains 472 entries. Ignore any unrelated earlier project file named mrna_samples.json.
2. POST /molecular-profiles/skcm_tcga_rna_seq_v2_mrna/molecular-data/fetch?projection=SUMMARY with JSON {"sampleIds":["<first ID from step 1>"]}. Deduplicate integer entrezGeneId values and sort numerically. A first-specimen query could miss genes available only in other specimens.
3. POST to the same endpoint with {"entrezGeneIds":[...],"sampleListId":"skcm_tcga_rna_seq_v2_mrna"}. Use the 51 batches in gene_ids.tsv. The first 50 have 400 genes each and the last has 339. Within each batch preserve response order. Concatenate the batches in query order. There was no separate studyId, paging, sorting or normalisation parameter in the request.
4. Retain entrezGeneId, sampleId, patientId and value, in that order. The historical Python csv.DictWriter used tab separation, UTF-8, a header and CRLF, ignoring extra fields. Headers specified application/json for Accept and Content-Type and Mozilla/5.0 for User-Agent. Timeout was 180 seconds with at most four attempts per request. Retry delays were 3, 6 and 9 seconds. Actual retry counts are unknown.

## Checks and limits

The original and frozen TSV files are byte-identical. Each batch has exactly one observation per gene and specimen. All 9,600,008 values are finite and non-negative. Each specimen maps to a single patient. An earlier 305-gene export matched on all 143,960 gene–specimen pairs, patient IDs and numeric values. It covers only part of the full file and comes from the same data source. The batch hashes use decimal gene IDs in ascending order, one LF after each ID, encoded as UTF-8. The list hashes use the same newline convention. The file hash refers to original bytes.

The independent live checks used HTTPS and the current public sample list. They agreed on all 472 specimen IDs and their order, and on the 20,339 unique genes for the first specimen. No current full-matrix equivalence is inferred. The live checks are optional and contact the public service using curl. Run from this directory with Python 3.12 or later. Use unused output names. No local specimen IDs are sent.

    python metadata.py current.json
    python check_probe.py gene_ids.tsv first_sample.json
    python cbio_audit.py path/to/full_mrna_data.tsv new_grid

Compare order_digest and sorted_digest to metadata_20261216.json and same_genes to probe_20261216.json. The offline grid check needs only the frozen TSV. The optional flags --samples, --subset and --original require author-side archives, respectively full_samples.json, the earlier mrna_data.tsv and the original full_mrna_data.tsv. The original has the same hash as the frozen file. Live data may change. A failed digest comparison requires a new provenance assessment.

[API documentation](https://docs.cbioportal.org/web-api-and-clients/) · [DataHub profile](https://github.com/cBioPortal/datahub/blob/master/public/skcm_tcga/meta_mrna_seq_v2_rsem.txt) · [Study](https://www.cbioportal.org/study/summary?id=skcm_tcga)
