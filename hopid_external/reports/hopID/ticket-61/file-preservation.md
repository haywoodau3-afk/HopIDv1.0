# File-byte preservation

The frozen protocol records the E8 source as 111,213 bytes with SHA-256 `7d2156aa30fa67f181f5bd283ed49c1a69941fa231c04a23e7f1c9bb7078fc0c`. During T61, the report evidence PDB and archived replay PDB both measured 111,213 bytes and had that same digest; a byte comparison returned identical. The duplicate replay copy has since been removed. The release retains one canonical copy under `evidence/`, and the replay launcher points the unchanged runner at those bytes.

The first replay command stopped at dependency resolution before the E8 Python runner launched. T76 later completed an independent fresh-key replay from the extracted release. The runner reads `HOST.read_bytes()` and writes results/figures under its output folder; it does not open the host for writing.

```sh
shasum -a 256 reports/hopID/ticket-61/evidence/1hrc.pdb
```

The canonical file's hash is `7d2156aa30fa67f181f5bd283ed49c1a69941fa231c04a23e7f1c9bb7078fc0c`. T61's historical duplicate-copy equality check remains recorded above; the current tree stores one file.
