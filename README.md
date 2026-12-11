# mudskipper

Upstream: [OceanGenomics/mudskipper](https://github.com/OceanGenomics/mudskipper).

## Bug fixes in this fork

- **Transcript coordinates:** When exon rows from different transcripts were interleaved, the exon offset from one transcript could carry over to another. This could place single-end alignments past the transcript end and cause valid paired-end alignments to be discarded. Exons are now ordered within each transcript, and their cumulative offset starts at zero for each transcript.
- **Paired-end grouping:** Mates with the same query name (QNAME) were not reliably paired when their records were nonadjacent within the group. The reader now considers all READ1/READ2 combinations, requires matching numeric `HI` tags when both are present, and checks mate reference and position when available. Secondary alignments remain eligible. All compatible pairs are passed to projection; a paired-end query with no valid pair is skipped with a warning.
