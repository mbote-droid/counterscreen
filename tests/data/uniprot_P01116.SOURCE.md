# uniprot_P01116.fasta

- Source: UniProt, accession P01116 (KRAS, human), `https://rest.uniprot.org/uniprotkb/P01116.fasta`.
- Retrieved: 10 December 2026, through a web-fetch tool.
- **Provenance caveat.** The sandbox could not download the file directly (host blocked), and the fetch tool returns a model's reading of the page, not raw bytes. The sequence in this fixture was transcribed from that output and has not been compared byte for byte with a UniProt download.
- To close the caveat: download the FASTA from UniProt, replace `uniprot_P01116.fasta` with it, and run `make test`. `tests/contract/test_plumbing_input.py` fails if the transcription differs.
