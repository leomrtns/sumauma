"""Exercise model adapters without network access, PyTorch or NumPy."""

from contextlib import nullcontext
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

from sumauma import models
from sumauma.store import Store


class Rows:
    """Leave recognisable sentinel coordinates at either end and in padding."""

    def __getitem__(self, index):
        batch, positions = index
        return [[batch + 1, j] for j in range(8)][positions]


def inference(prost=False):
    tokenizer = Mock(eos_token_id=2, unk_token_id=3, all_special_ids=[0, 1, 2, 3])
    tokenizer.encode.return_value = list(range(10, 30))
    batch = tokenizer.return_value
    batch.to.return_value = batch
    batch.input_ids.tolist.return_value = [[1, 11, 12, 13, 2], [1, 10, 2, 0, 0]][:1 if prost else 2]
    batch.attention_mask.tolist.return_value = [[1, 1, 1, 1, 1], [1, 1, 1, 0, 0]][:1 if prost else 2]
    network = Mock()
    network.config.num_hidden_layers = 2
    tensor = Mock()
    tensor.float.return_value.cpu.return_value.numpy.return_value = Rows()
    output = SimpleNamespace(last_hidden_state=tensor, hidden_states=(None, tensor, None))
    network.return_value = network.get_encoder.return_value.return_value = output
    network.generate.return_value = [Mock()]
    network.generate.return_value[0].tolist.return_value = [0, 10, 11, 12]
    metadata = dict(model="Rostlab/ProstT5" if prost else "facebook/esm2_t6_8M_UR50D",
                    revision="a" * 40, layer=2 if prost else 1, device="cpu")
    return SimpleNamespace(inference_mode=nullcontext), tokenizer, network, metadata


class TestModels(unittest.TestCase):
    def setUp(self):
        folder = TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.source = Path(folder.name) / "input.faa"
        self.target = Path(folder.name) / "output.sma"

    def test_checkpoint_revision(self):
        hf = Mock()
        hf.__version__ = "fixture"
        config = SimpleNamespace(num_hidden_layers=6, _commit_hash="a" * 40)
        hf.AutoConfig.from_pretrained.return_value = config
        with patch.dict("sys.modules", torch=SimpleNamespace(__version__="fixture"), transformers=hf):
            _, _, _, info = models._load("facebook/esm2_t6_8M_UR50D", "main", None, "cpu", False, True)
            self.assertEqual(info["layer"], 6)
            self.assertEqual(info["revision"], config._commit_hash)
            for factory in hf.EsmModel, hf.EsmTokenizer:
                kwargs = factory.from_pretrained.call_args.kwargs
                self.assertEqual(kwargs["revision"], info["revision"])
                self.assertTrue(kwargs["local_files_only"])
            with self.assertRaises(ValueError):
                models._load("facebook/esm2_t6_8M_UR50D", "main", 7, "cpu", False, True)

    def test_esm_batch(self):
        self.source.write_text(">long description\nmK\nj\n>short\nA\n")
        backend = inference()
        with patch.object(models, "_load", return_value=backend):
            models.embed_fasta(self.source, self.target, layer=1, batch_size=2)
        self.assertEqual(backend[1].call_args.args[0], ["MKX", "A"])
        self.assertTrue(backend[2].call_args.kwargs["output_hidden_states"])
        with Store(self.target) as store:
            self.assertEqual(store.metadata["layer"], 1)
            self.assertEqual(list(store), ["long", "short"])
            self.assertEqual(store["long"].sequence, "mKj")
            self.assertEqual(store["long"].vectors.tolist(), [[1, 1], [1, 2], [1, 3]])
            self.assertEqual(store["short"].vectors.tolist(), [[2, 1]])
            self.assertIsNone(store["long"].three_di)

    def test_prostt5(self):
        self.source.write_text(">test\nUZA\n")
        backend = inference(prost=True)
        with patch.object(models, "_load", return_value=backend):
            models.embed_fasta(self.source, self.target, model="prostt5", three_di=True)
        self.assertEqual(backend[1].call_args.args[0], ["<AA2fold> X X A"])
        settings = backend[2].generate.call_args.kwargs
        self.assertFalse(settings["do_sample"])
        self.assertEqual(settings["min_new_tokens"], 3)
        self.assertEqual(settings["max_new_tokens"], 3)
        self.assertEqual(settings["prefix_allowed_tokens_fn"](0, None), list(range(10, 30)))
        with Store(self.target) as store:
            record = store["test"]
            self.assertEqual(record.sequence, "UZA")
            self.assertEqual(record.three_di, "acd")
            self.assertEqual(record.vectors.shape, (3, 2))

    def test_invalid_tokens_and_states(self):
        self.source.write_text(">test\nAAA\n")
        for ids, predicted in [([1, 10, 2], [0, 10, 11, 12]), ([1, 10, 3, 10, 2], [0, 10, 11, 12]),
                               ([1, 10, 10, 10, 2], [0, 10, 2]), ([1, 10, 10, 10, 2], [0, 10, 0, 10])]:
            backend = inference(prost=True)
            backend[1].return_value.input_ids.tolist.return_value = [ids]
            backend[1].return_value.attention_mask.tolist.return_value = [[1] * len(ids)]
            backend[2].generate.return_value[0].tolist.return_value = predicted
            with patch.object(models, "_load", return_value=backend), self.assertRaises(ValueError):
                models.embed_fasta(self.source, self.target, model="prostt5", three_di=True)
            self.assertFalse(self.target.exists())

    def test_malformed_inputs(self):
        for bad in ["", ">x", "AA", ">x\nA-\n", ">x\nA\n>x\nB", ">\nAC", ">x\nA B\n"]:
            self.source.write_text(bad)
            with self.assertRaises(ValueError):
                list(models.read_fasta(self.source))
        self.source.write_text(">long\n" + "A" * 1023)
        with patch.object(models, "_load", return_value=inference()), self.assertRaisesRegex(ValueError, "1022"):
            models.embed_fasta(self.source, self.target)
        for bad in [dict(batch_size=0), dict(three_di=True), dict(three_di=True, model="prostt5", batch_size=2)]:
            with self.assertRaises(ValueError):
                models.embed_fasta(self.source, self.target, **bad)


if __name__ == "__main__":
    unittest.main()
