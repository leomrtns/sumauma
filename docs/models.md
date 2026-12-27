# Residue embeddings from protein sequences

Use the optional Python adapter to run a pretrained encoder on an ungapped protein FASTA file. It writes a [representation store](store.md) containing the original sequences and one float32 vector per residue. With ProstT5 the same file can include predicted 3Di states. Downstream [alignment](alignment.md) uses the stored rows without loading a language model.

## First run

In a Python environment with a suitable [PyTorch distribution](https://pytorch.org/get-started/locally/), install the optional dependencies from the repository root. The first run needs access to Hugging Face and its model download servers. The globin example also retrieves a small, checksum-verified reference alignment from GitHub.

```sh
python -m pip install '.[models]'
mkdir -p build
python examples/globins.py --fasta build/globins4.sto > build/globins.faa
python -m sumauma.models build/globins.faa build/globins.sma --model esm2-8m --batch-size 4
```

Check that both identifiers and residue coordinates survive the conversion before interpreting an alignment.

```python
from sumauma import align_path
from sumauma.store import Store

with Store("build/globins.sma") as store:
    print(store.metadata)
    a, b = store["HBB_HUMAN"], store["HBA_HUMAN"]
    assert a.vectors.shape == (146, 320)
    assert b.vectors.shape == (141, 320)
    path = align_path(a.sequence, b.sequence, embeddings=(a.vectors, b.vectors))
    print(path.alignment.score, len(list(path.pairs())))
```

The second number counts aligned residue pairs, including mismatches. The score uses cosine similarity and the default gap costs. It has no significance calibration. The globins illustrate the workflow in one family. They cannot establish comparative accuracy or independence from pretraining data.

## Checkpoints and coordinates

| Model option | Hugging Face checkpoint | Encoder layers | Coordinates per residue |
| --- | --- | ---: | ---: |
| `esm2-8m` (default) | [facebook/esm2_t6_8M_UR50D](https://huggingface.co/facebook/esm2_t6_8M_UR50D) | 6 | 320 |
| `esm2-35m` | [facebook/esm2_t12_35M_UR50D](https://huggingface.co/facebook/esm2_t12_35M_UR50D) | 12 | 480 |
| `esm2-650m` | [facebook/esm2_t33_650M_UR50D](https://huggingface.co/facebook/esm2_t33_650M_UR50D) | 33 | 1,280 |
| `prostt5` | [Rostlab/ProstT5](https://huggingface.co/Rostlab/ProstT5) | 24 | 1,024 |

Read the checkpoint's model card and licence before use or redistribution. The package contains no weights. Choose `--revision` to specify a commit, tag or branch. The default is `main`. The adapter resolves the configuration to a commit, uses that commit for the tokenizer and weights and records it in the store. Set `HF_HOME` before starting Python to choose the cache location. For a repeat analysis, supply the recorded commit and use `--offline` with a populated cache.

The first word of each FASTA header is the unique identifier. Wrapped sequence lines must contain only ASCII letters. Keep the original case in the store. Model input is uppercased. ESM-2 maps J to X and rejects sequences longer than 1,022 residues to keep the two special tokens inside a 1,024-token window. ProstT5 maps U, Z, O, B and J to X, inserts spaces between letters and adds the `<AA2fold>` direction token. Neither path silently truncates or splits inputs.

The encoder runs in evaluation mode with gradients disabled. The adapter checks token counts and removes the leading token, end marker and right padding. Row zero then corresponds to residue zero. The default layer is the final encoder output. Pass `--layer 0` for the input hidden state or a positive layer index through the encoder depth. The store records the model, resolved revision, layer, preparation, device, batch size and library versions. Compare vectors only when their representation and preprocessing agree.

For Python callers, `sumauma.models.read_fasta(path)` yields identifier and sequence pairs. `sumauma.models.embed_fasta(source, output, model="esm2-8m", revision="main", layer=None, device="cpu", batch_size=1, three_di=False, offline=False)` writes the store and returns `None`. A successful run replaces an existing output. Invalid sequences, unsupported layers and inconsistent token counts raise `ValueError`. Download, device and memory failures propagate from the model libraries.

Increase `--batch-size` for similar lengths if memory permits. Each batch pads to its longest sequence. For fixed model size, encoder attention takes quadratic time in the padded length per sequence. Intermediate layers can increase memory use because the model returns every hidden state. Storage for the vectors uses four bytes times the number of residues times the width. Use `--device cuda:0` for a compatible accelerator. The default device is CPU.

## Sequence-derived 3Di states

ProstT5 requires substantially more memory than the smallest ESM-2 model. The optional decoder generates one lowercase state per residue from the encoder output. Use a batch size of one.

```sh
python -m sumauma.models build/globins.faa build/prost.sma --model prostt5 --three-di
```

```python
from sumauma.store import Store

with Store("build/prost.sma") as store, open("build/globins.3di.fasta", "w") as output:
    store.write_fasta(output, three_di=True)
```

Greedy decoding selects the highest-scoring allowed token at each step. Only the 20 3Di states are allowed. Generation stops after exactly the input residue count, excluding the decoder start token. This differs from sampled translations in the upstream examples. Choosing an intermediate embedding layer affects the stored vectors only. The decoder always uses the final encoder output. The states are predictions from the amino acid sequence and may share its errors. Keep their provenance distinct from 3Di extracted from coordinates.

## References

- [Lin et al. (2023)](https://doi.org/10.1126/science.ade2574) describe ESM-2 and the structural information captured by its representations.
- [Heinzinger et al. (2024)](https://doi.org/10.1093/nargab/lqae150) introduce ProstT5. The [authors' examples](https://github.com/mheinzinger/ProstT5) explain the input prefix and the distinction between amino acid and 3Di tokens.
- [Van Kempen et al. (2024)](https://doi.org/10.1038/s41587-023-01773-0) define the 3Di structural alphabet used by Foldseek.
