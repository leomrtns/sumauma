"""Optional ESM-2 and ProstT5 inference for residue representation stores."""

import argparse
from itertools import chain, islice
from pathlib import Path
import re

_MODELS = {
    "esm2-8m": "facebook/esm2_t6_8M_UR50D",
    "esm2-35m": "facebook/esm2_t12_35M_UR50D",
    "esm2-650m": "facebook/esm2_t33_650M_UR50D",
    "prostt5": "Rostlab/ProstT5",
}
_STATES = "acdefghiklmnpqrstvwy"
_PREFIX = "<AA2fold>"


def read_fasta(path, *, aligned=False):
    """Yield unique identifiers and ASCII rows in file order. Allow hyphens only with aligned=True."""
    pattern = re.compile("[A-Za-z-]+" if aligned else "[A-Za-z]+")
    seen = set()
    name = None
    pieces = []
    with open(path, encoding="utf-8") as source:
        for number, line in enumerate(source, 1):
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                if name is not None:
                    if not pieces:
                        raise ValueError(f"empty sequence for {name}")
                    yield name, "".join(pieces)
                fields = line[1:].split()
                if not fields or not fields[0].isascii() or not fields[0].isprintable() or fields[0] in seen:
                    raise ValueError(f"invalid or repeated FASTA identifier at line {number}")
                name = fields[0]
                seen.add(name)
                pieces.clear()
            elif not name or not pattern.fullmatch(line):
                raise ValueError(f"invalid FASTA sequence at line {number}")
            else:
                pieces.append(line)
    if not pieces:
        raise ValueError("empty FASTA or final sequence")
    yield name, "".join(pieces)


def _load(repo, revision, layer, device, three_di, offline):
    try:
        import torch
        import transformers as hf
    except ImportError as exc:
        raise ImportError("install the optional dependencies with pip install 'sumauma[models]'") from exc

    # Resolve mutable names once so the model, tokenizer and provenance agree.
    config = hf.AutoConfig.from_pretrained(repo, revision=revision, local_files_only=offline)
    commit = getattr(config, "_commit_hash", None) or revision
    if not re.fullmatch("[0-9a-f]{40}", commit):
        raise ValueError("could not resolve the checkpoint revision to a commit")
    depth = config.num_hidden_layers
    if layer is None:
        layer = depth
    if not 0 <= layer <= depth:
        raise ValueError(f"choose a layer from 0 through {depth}")
    kwargs = dict(revision=commit, local_files_only=offline)
    if repo == _MODELS["prostt5"]:
        tokenizer = hf.T5Tokenizer.from_pretrained(repo, do_lower_case=False, legacy=True, **kwargs)
        cls = hf.T5ForConditionalGeneration if three_di else hf.T5EncoderModel
        model = cls.from_pretrained(repo, config=config, **kwargs)
    else:
        tokenizer = hf.EsmTokenizer.from_pretrained(repo, **kwargs)
        model = hf.EsmModel.from_pretrained(repo, config=config, add_pooling_layer=False, **kwargs)
    model.to(device).eval()
    tokenizer.padding_side = "right"
    metadata = dict(model=repo, revision=commit, layer=layer, device=str(device),
                    torch=str(torch.__version__), transformers=hf.__version__)
    return torch, tokenizer, model, metadata


def _state_ids(tokenizer):
    ids = tokenizer.encode(" ".join(_STATES), add_special_tokens=False)
    if len(ids) != len(_STATES) or len(set(ids)) != len(ids) or set(ids) & set(tokenizer.all_special_ids):
        raise ValueError("expected one distinct ProstT5 token per 3Di state")
    return dict(zip(ids, _STATES))


def _predict_states(model, encoded, mask, states, length):
    # One decoder start token precedes exactly one constrained token per residue.
    prediction = model.generate(encoder_outputs=encoded, attention_mask=mask,
                                min_new_tokens=length, max_new_tokens=length,
                                num_beams=1, do_sample=False,
                                prefix_allowed_tokens_fn=lambda _row, _ids: list(states))
    ids = prediction[0].tolist()[1:]
    if len(ids) != length or any(token not in states for token in ids):
        raise ValueError("invalid ProstT5 output length or state")
    return "".join(states[token] for token in ids)


def _records(records, batch_size, torch, tokenizer, model, metadata, three_di):
    prost = metadata["model"] == _MODELS["prostt5"]
    encoder = model.get_encoder() if three_di else model
    states = _state_ids(tokenizer) if three_di else None
    layer = metadata["layer"]
    intermediate = layer != model.config.num_hidden_layers
    replace = "UZOBJ" if prost else "J"
    while batch := list(islice(records, batch_size)):
        texts = []
        for name, sequence in batch:
            if not prost and len(sequence) > 1022:
                raise ValueError(f"{name} exceeds the ESM-2 limit of 1022 residues")
            letters = re.sub(f"[{replace}]", "X", sequence.upper())
            texts.append(_PREFIX + " " + " ".join(letters) if prost else letters)
        tokens = tokenizer(texts, padding=True, truncation=False, return_tensors="pt")
        for (name, sequence), ids, mask in zip(batch, tokens.input_ids.tolist(),
                                              tokens.attention_mask.tolist(), strict=True):
            # Both encoders add a single leading token and a final EOS.
            end = len(sequence) + 2
            if (len(mask) != len(ids) or mask != [1] * end + [0] * (len(mask) - end)
                    or ids[end - 1] != tokenizer.eos_token_id
                    or tokenizer.unk_token_id in ids[:end]):
                raise ValueError(f"{name} did not tokenise to one known token per residue plus prefix and EOS")
        tokens = tokens.to(metadata["device"])
        with torch.inference_mode():
            encoded = encoder(input_ids=tokens.input_ids, attention_mask=tokens.attention_mask,
                              output_hidden_states=intermediate, return_dict=True)
            hidden = encoded.hidden_states[layer] if intermediate else encoded.last_hidden_state
            prediction = None
            if three_di:
                prediction = _predict_states(model, encoded, tokens.attention_mask, states, len(batch[0][1]))
            vectors = hidden.float().cpu().numpy()
        # Avoid keeping every previous layer alive during the next encoder pass.
        del hidden, encoded, tokens
        for i, (name, sequence) in enumerate(batch):
            yield name, sequence, vectors[i, 1:len(sequence) + 1], prediction


def embed_fasta(source, output, *, model="esm2-8m", revision="main", layer=None,
                device="cpu", batch_size=1, three_di=False, offline=False):
    """Encode a FASTA file into a store. The default layer is the encoder output."""
    from .store import write_store

    if model not in _MODELS or not isinstance(batch_size, int) or batch_size < 1:
        raise ValueError("expected a supported model and a positive batch size")
    if layer is not None and (not isinstance(layer, int) or layer < 0):
        raise ValueError("expected a non-negative layer index")
    if three_di and (model != "prostt5" or batch_size != 1):
        raise ValueError("3Di prediction requires prostt5 and a batch size of one")
    if Path(source).resolve() == Path(output).resolve():
        raise ValueError("use a separate store path")
    records = read_fasta(source)
    first = next(records)
    torch, tokenizer, network, metadata = _load(_MODELS[model], revision, layer, device, three_di, offline)
    metadata.update(batch_size=batch_size, truncation=False,
                    preprocessing="uppercase, UZOBJ to X, <AA2fold>" if model == "prostt5" else "uppercase, J to X",
                    three_di="ProstT5 greedy constrained decoding" if three_di else None)
    vectors = _records(chain([first], records), batch_size, torch, tokenizer, network, metadata, three_di)
    write_store(output, vectors, metadata)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="ungapped protein FASTA")
    parser.add_argument("output", type=Path, help="output representation store (.sma)")
    parser.add_argument("--model", choices=_MODELS, default="esm2-8m")
    parser.add_argument("--revision", default="main", help="Hugging Face commit, tag or branch")
    parser.add_argument("--layer", type=int, help="encoder layer, default final")
    parser.add_argument("--device", default="cpu", help="PyTorch device, default cpu")
    parser.add_argument("--batch-size", type=int, default=1)
    parser.add_argument("--three-di", action="store_true", help="also predict 3Di states using ProstT5")
    parser.add_argument("--offline", action="store_true", help="load only cached model files")
    args = parser.parse_args()
    try:
        embed_fasta(args.input, args.output, model=args.model, revision=args.revision, layer=args.layer,
                    device=args.device, batch_size=args.batch_size, three_di=args.three_di, offline=args.offline)
    except (ValueError, ImportError, OSError, RuntimeError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
