# No annotation tools; ncRNA fraction as evidence

## Intent

The pipeline stops producing annotation. Users who have gene, TE, repeat or
structural RNA annotation still pass it with `classify --annotation`, where it
supports or contradicts a call and never changes the class.

## Changes (agreed with the user, 2026-12-08)

1. Remove `annotate-loci`, `te-library`, `environment-te.yml`, their tests and docs.
2. Keep `--annotation`, the report ORF track, and miRDeep-P2 as they are.
3. Fix `setup --data`: it runs `extras/fetch_ncrna_db.sh`, removed from the repo
   in ca6ddc2.
4. Keep `mapping --ncrna-db`; also align the removed reads to the genome into
   `<prefix>.ncrna_removed.bam`.
5. `classify --ncrna-bam` (optional) adds `ncrna_fraction` per locus: removed /
   (removed + kept) read mass, 1/NH weighted. Above `ncrna.max_fraction` the
   confidence drops by `ncrna.nudge` and `review` is set. It never raises
   confidence and never changes the class. miRNA and ambiguous calls get the
   value only. Without the option, outputs are byte-identical to before.

## Builder's calls (not discussed)

- Defaults: `max_fraction: 0.5`, `nudge: 0.05`. Not calibrated on data.
- Loci are still called from the kept reads only.

## Limits

The fraction says reads resemble Rfam structural RNA, not which gene is there.
Loci made only of removed reads are not reported.
