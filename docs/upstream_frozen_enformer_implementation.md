
# Frozen Enformer implementation

The manuscript analyses used `enformer-pytorch` 0.8.10 with checkpoint `EleutherAI/enformer-official-rough`. A 393,216-bp sequence was constructed with the genomic position of each variant at the input center. Reference and alternate predictions were generated in forward and reverse-complement orientations and averaged. The model was loaded with `use_tf_gamma=False`; `enformer_safe_gamma.py` changes the device used for analytic gamma normalization but does not replace it with TensorFlow-compatible precomputed gamma features.

This release preserves the inference arithmetic used for both focal and null variants. The metric/export scope is restricted to the four comparisons reported in the manuscript. Any future alternative implementation must be versioned separately and must not silently replace the frozen manuscript workflow.

Frozen environment versions recovered from the cluster environment:

- enformer-pytorch 0.8.10
- torch 2.5.1
- numpy 1.26.4
- pandas 2.2.2
- scipy 1.10.1
- matplotlib 3.9.2
- pyfaidx 0.8.1.3
- biopython 1.85

Current corrected Enformer outputs use the all-genes background of 1,000 unique variants and strand-aware TSS assignment. See fixed_variant_inference.md and data/provenance/enformer_metric_source.json for the current input and result identities.
