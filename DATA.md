# Data

Generated figure runs and dated working copies are not in git. They live in the RNAlab S3 bucket (account 797308887321, profile default):

- figures/tree/runs/: s3://petadex/plasticome-v2/figure-runs/
- 2026-11-15 backups of intro figures 1a/1b: s3://petadex/plasticome-v2/figure-backups-20261115/ (paths mirror this repo)

```bash
aws s3 sync s3://petadex/plasticome-v2/figure-runs/ figures/tree/runs/ --exclude README.md --exclude MD5SUMS
```

Archived 2026-12-13; each folder has a README.md and MD5SUMS.
