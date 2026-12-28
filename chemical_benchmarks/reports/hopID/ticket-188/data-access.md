# T188 · Access check for genuine watermark outputs

**Check date:** 2026-12-23 UTC  
**Outcome:** no matched marked/unmarked redox-protein coordinate pair was located in the public source package. Two conditional generation routes exist.

## SynthIDBio

- The [official SynthIDBio repository](https://github.com/google-deepmind/synthidbio) describes both sequence marking and a structure method based on fine-tuned AlphaFold 3.
- The repository points to AlphaFold 3 instructions for obtaining the structure weights. Its weight terms and prohibited-use policy apply. Weight availability does not itself supply a matched output pair or grant unrestricted use.
- The article's data statement says the training/evaluation inputs are from public sources and that source data are provided. The publicly identified records reviewed here describe inputs and measured/scored outcomes. They do not identify a downloadable matched pair of redox-containing marked and unmarked coordinate files for this paper's analysis.
- The repository is not a coordinate benchmark collection. Its current file listing includes sequence code and policy/readme files; it does not list a paired structure-output bundle.
- Running inference would require compatible AlphaFold 3 setup and an appropriate structure input with suitable cofactors. This plan excludes model training, and local inference has not been qualified for time, storage, hardware, output terms, or redox-site completeness.

## FoldMark

- The [official FoldMark repository](https://github.com/zaixizhang/FoldMark) includes code and instructions for demo/web use and reported reproduction workflows.
- The public materials reviewed do not establish a ready-to-use paired set of original and watermarked coordinates for an ET benchmark with assigned redox states and matched kinetics.
- An online demo or a local model could potentially generate a pair, but exact input/output, version, baseline pairing, model/checkpoint access, upstream model terms, compute and output rights need to be frozen and verified before T189.
- FoldMark is generator-coupled and its user/message recovery task differs from a simple chemical-fidelity comparison. T189 must compare coordinates and descriptors only and must not rank watermark detection against HopID without equivalent tasks and access.

## Other available resources

The RCSB/wwPDB provides public structural records, and individual ET papers identify specific measured systems. Those resources support candidate reference structures. They are not watermarked outputs. Ordinary AI predictions are also not watermarked outputs. Neither substitutes for a genuine pair in T189.

## T189 disposition

**Current availability:** no qualifying matched pair identified. **Potential route:** acquire or generate a pair with a permitted SynthIDBio or FoldMark workflow, then verify provenance and exact experimental-system suitability. **Author outreach:** not initiated. The local ticket's requirement for separate approval before outreach remains in force. If no permitted pair can be produced, close T189 as a documented skip and omit watermark-effect claims.

## Sources

- [SynthIDBio Nature paper](https://www.nature.com/articles/s41586-026-10965-y)
- [SynthIDBio official repository](https://github.com/google-deepmind/synthidbio)
- [AlphaFold 3 model parameter terms](https://github.com/google-deepmind/alphafold3/blob/main/WEIGHTS_TERMS_OF_USE.md)
- [FoldMark official repository](https://github.com/zaixizhang/FoldMark)
- [RCSB PDB 1JZF](https://www.rcsb.org/structure/1JZF)
- [wwPDB PDB 6MJT](https://www.wwpdb.org/pdb?id=pdb_00006mjt)
