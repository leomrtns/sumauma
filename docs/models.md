# Protein representations and Raman measurements

Use the optional Python adapter to run a pretrained encoder on an ungapped protein FASTA file. It writes a [representation store](store.md) containing the original sequences and one float32 vector per residue. With ProstT5 the same file can include predicted 3Di states. Downstream [alignment](alignment.md) uses the stored rows without loading a language model.

## First run

In a Python environment with a suitable [PyTorch distribution](https://pytorch.org/get-started/locally/), install the optional dependencies from the repository root. The first run needs access to Hugging Face and its model download servers. The globin example also retrieves a small, checksum-verified reference alignment from GitHub.

```sh
python -m pip install '.[models]'
mkdir -p build
python benchmarks/globins.py --fasta build/globins4.sto > build/globins.faa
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

For Python callers, `sumauma.models.read_fasta(path, aligned=False)` yields identifier and sequence pairs. Only the file reader accepts hyphens with `aligned=True`. `sumauma.models.embed_fasta(source, output, model="esm2-8m", revision="main", layer=None, device="cpu", batch_size=1, three_di=False, offline=False)` writes the store and returns `None`. A successful run replaces an existing output. Invalid sequences, unsupported layers and inconsistent token counts raise `ValueError`. Download, device and memory failures propagate from the model libraries.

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

## Predicted structural profiles

For a CPU comparison use the same verified FASTA for all models. The [globin example](../benchmarks/globins.py) reports residue pair precision and recall against the same reference for each method. Its optional local comparisons report how much of the full vector path survives quantisation or a restricted search. Generate features once and measure inference separately from reuse.

```sh
python benchmarks/globins.py build/globins4.sto --store build/globins.sma --quantised --fft
python benchmarks/globins.py build/globins4.sto --store build/prost.sma
```

If you already have Foldseek weights, generate paired FASTAs directly. This path requires the external executable, without PyTorch or Hugging Face at runtime. For missing weights inspect the [installed catalogue and download instructions](store.md#downloading-databases) first. Resources named `ProstT5` and `ModernProst` depend on the installed version and build options. Check their separate terms. For example, the following commands assume the downloaded ModernProst directory is `build/modern-weights/db`.

```sh
python -m sumauma.io tracks build/globins.faa build/modern \
  --model ModernProst --weights build/modern-weights/db
python benchmarks/globins.py build/globins4.sto \
  --tracks build/modern/tracks_aa.fa build/modern/tracks_3di.fa
```

`sumauma.io.foldseek_tracks(source, folder, model=..., weights=..., foldseek="foldseek")` invokes `createdb` with the selected local checkpoint. Use a GGUF file or a directory containing `modernprost-f16.gguf` or `prostt5-f16.gguf`. The manifest records the executable version and hashes of weights, sequence input and exported tracks. The wrapper checks identifiers and residue order against the input. ModernProst supplies profiles. The adapter uses `profile2consensus` to obtain one 3Di symbol per residue, losing profile uncertainty and omitting the separate 12-state alphabet. `--model ProstT5` exports the predicted 3Di sequence directly. Both outputs lack coordinates. `--tracks` compares state identities after case normalisation and checks all four source proteins. Treat correlated predictions from the same sequence as dependent evidence.

The [Foldseek interface for ModernProst](https://github.com/steineggerlab/foldseek/blob/1eb9f2fc3973b439daf66d7dc9ededfbcebf62b3/README.md#create-custom-profile-database-from-protein-sequence-fasta) requires `--modernprost-model`. The tested release 11-b853a93 did not expose this option. The adapter reports its absence before attempting inference. Tests cover command construction and real structure extraction separately. No pretrained checkpoint was accessible for the example measurements.

## Raman registration

The [Raman example](../benchmarks/raman.py) uses real point spectra and a hyperspectral image from [Photothermal Spectroscopy Corp., PTIR5 reference data](https://github.com/photothermal/ptir5-reference-data/tree/44107e03c785c5e7f22e56ed3981fac0d9a625ec/real-world), released under [CC0 1.0](https://github.com/photothermal/ptir5-reference-data/blob/44107e03c785c5e7f22e56ed3981fac0d9a625ec/LICENSE). Run either acquisition independently. The point file is 206,624 bytes and the image file is 33,507,192 bytes. The example checks the pinned size and SHA-256 before opening either HDF5 file. Omit `--download` to work offline.

```sh
python -m pip install '.[raman]'
python benchmarks/raman.py build --download
python benchmarks/raman.py build --download --image --save build/raman.npz
```

The measurements below used NumPy 2.3.5 and h5py 3.16.0 with one BLAS thread. The selected Raman channel has an instrument-supplied uniform shift grid with step 1.926854 cm⁻¹. The reader checks units, spacing and common origin and retains 104 bins from 900 to 1100 cm⁻¹. It excludes the optical and infrared measurements. It removes a linear baseline joining the means of the outer five channels at each end. The twelve point acquisitions use the first timestamp as reference. Each pixel in the 51 × 51 Raman image uses the central pixel as reference. Spatial positions remain separate.

For each spectrum, `sumauma.inference.cross_correlate` computes the sum of reference intensity at i times sample intensity at i + lag over the overlap. The example divides by the product of the full spectral norms and chooses the greatest score within ±6 channels. Exact ties favour smaller absolute lags, then the lower signed lag. Positive displacement places a sample feature at a higher wavenumber. The native computation takes O(n log n) time and O(n) scratch per n-channel spectrum. The optional new archive retains `axis` in cm⁻¹ and four arrays in acquisition order or original pixel layout. These give `shift` in cm⁻¹, dimensionless `correlation`, the original baseline-corrected `peak` position in cm⁻¹ and signed trapezoidal `area` in intensity times cm⁻¹.

The point spectra gave zero lag and median correlation 0.9993. Of 2,601 image pixels, 2,600 gave zero lag and one gave +1 channel. Median correlation was 0.9979. Both recovered an artificial +3-channel displacement without wrapping. Spatial variation may reflect chemistry. These measurements do not independently calibrate the instrument or justify nonlinear spectral warping.

### Simulated degradation

A separate test takes the reference band divided by its maximum absolute intensity as known truth. It averages adjacent channels with weights ¼, ½, ¼, repeats endpoints at the boundaries and adds independent Gaussian noise with standard deviation 0.03 and NumPy seed 42. `posterior_linear_gaussian` uses unit-variance independent prior coefficients. One basis is the identity, the other retains the lowest 34 orthonormal cosine modes. The example propagates the full posterior covariance back to intensity space before averaging marginal standard deviations over channels.

| Reference | Blurred noisy RMSE | Independent intensities RMSE | 34 modes RMSE |
| --- | ---: | ---: | ---: |
| First point | 0.0242 | 0.1189 | 0.0156 |
| Central pixel | 0.0251 | 0.1189 | 0.0162 |

The full inverse amplified noise in attenuated modes. Restricting the basis lowered the error here and also reduced mean conditional standard deviation from 0.3430 to 0.0188. This choice was explored on these same spectra. A restricted basis can hide narrow peaks and understate uncertainty. The blur and noise are synthetic. Independent standards, measured instrument response and repeat acquisitions would be needed for quantitative reconstruction.

### Learning a spectral basis

The point experiment fixes rank three, uses the earliest eight acquisitions for training and holds out the remaining four. It divides every band by one scale, the median of the eight training maxima in absolute intensity. The four held-out spectra receive the same three-channel blur and independent white noise as above with seed 43. No held-out maximum, fitted shift or image pixel enters training. In [`sumauma.inference.LearnedGaussianInverse`](inference.md#learn-a-compact-signal-basis), principal component analysis fits the mean and basis on the complete training rows. With fixed blur, noise and unit prior variance the solver precomputes one conditional Gaussian gain and covariance. Each new observation then requires a linear prediction. This is a small CPU example of conditioning a learned representation on an explicit measurement process, inspired by the [Bayesian Anything Model](https://bayesian-anything-model.github.io/). The solution is exact only within this fixed linear Gaussian model.

Pooled over 416 intensities, observed RMSE was 0.0298. The learned inverse gave 0.0077 and the simpler unconditioned training mean gave 0.0067. The held-out spectra were similar enough for the mean to perform best. Mean conditional standard deviation was 0.0056 and only 325 of 416 channel values fell within 1.96 standard deviations of the estimate. These channels are correlated. Uncertainty omits discarded modes, uncertainty in the fitted basis and instrument mismatch. Four acquisitions from one collection cannot establish calibration across samples or instruments.

For a separate temporal comparison, [Poppe et al. (2024)](https://doi.org/10.17863/CAM.113166) provide kinetic Raman measurements. The [Scanalyser subset and attribution](https://github.com/nanophotonics/scanalyser/tree/76157cc4d3421d90a6334632ccc46458eed6f4c9/examples/data) identify three scans of 1,000 frames each under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). These selected transient events have time and detector axes. They are unsuitable as independent spatial calibration standards.

## References

- [Lin et al. (2023)](https://doi.org/10.1126/science.ade2574) describe ESM-2 and the structural information captured by its representations.
- [Heinzinger et al. (2024)](https://doi.org/10.1093/nargab/lqae150) introduce ProstT5. The [authors' examples](https://github.com/mheinzinger/ProstT5) explain the input prefix and the distinction between amino acid and 3Di tokens.
- [Van Kempen et al. (2024)](https://doi.org/10.1038/s41587-023-01773-0) define the 3Di structural alphabet used by Foldseek.
