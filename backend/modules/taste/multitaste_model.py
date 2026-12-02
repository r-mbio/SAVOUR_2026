"""
SAVOUR — Multi-Taste Model
Hybrid ensemble: rule/heuristic + sklearn RF + torch stub.
Trains sklearn models at startup from seed peptide CSVs.

B5 fix:
- All scorers now use canonical 15-dim _feature_vector from peptide_features.py
- The existing kokumi/umami/bitter classifiers retain their current negative sampling
  so their operating points stay stable.
- Sweet is trained as an additional classifier from its own seed set.
"""
from __future__ import annotations
import re
import csv
import json
import logging
import os
import threading
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np

from core.schemas import TasteScores, PeptideFeatures
from modules.peptides.peptide_features import compute_features, _feature_vector
from modules.taste.kokumi_scorer import score_kokumi
from modules.taste.umami_scorer import score_umami
from modules.taste.bitter_scorer import score_bitter
from modules.taste.sweet_scorer import score_sweet
from modules.taste.sweet_model import SweetTasteModel
from modules.taste.synergy_scorer import score_synergy

logger = logging.getLogger(__name__)

try:  # pre-load cuDNN so torch imports even when LD_LIBRARY_PATH lacks it (see core/cuda_env.py)
    from core.cuda_env import ensure_cudnn
    ensure_cudnn()
except Exception:  # pragma: no cover - best effort only
    pass


class TorchTastePredictor:
    """
    Placeholder for a future fine-tuned transformer/MLP taste model.
    Load weights via TORCH_TASTE_MODEL_PATH env var.
    Returns None if no weights are loaded.
    """
    def __init__(self):
        self._model = None
        self._loaded = False
        self._device = None

    def _resolve_device(self):
        try:
            import torch

            if torch.cuda.is_available():
                return torch.device("cuda:0")
        except Exception:
            pass
        return None

    def load_weights(self, path: Path) -> bool:
        try:
            import torch
            self._device = self._resolve_device()
            try:
                # allow loading pickled model objects when trusted
                self._model = torch.load(path, map_location="cpu", weights_only=False)
            except TypeError:
                # older pytorch versions or missing kwarg
                self._model = torch.load(path, map_location="cpu")
            if self._device is not None:
                self._model = self._model.to(self._device)
            self._model.eval()
            self._loaded = True
            logger.info(
                f"Torch taste model loaded from {path} "
                f"on {self._device.type if self._device is not None else 'cpu'}"
            )
            return True
        except Exception as e:
            logger.warning(f"Could not load torch model: {e}")
            return False

    def predict(self, sequences: List[str]) -> Optional[np.ndarray]:
        if not self._loaded or self._model is None:
            return None
        try:
            import torch
            device = self._device
            # Prefer transformer-style sequence models if available
            try:
                from models.transformer_peptide.model import encode_sequence
                # encode as LongTensor [B, L]
                xs = [encode_sequence(s, max_len=64) for s in sequences]
                x = torch.tensor(xs, dtype=torch.long)
                if device is not None:
                    x = x.to(device)
                with torch.no_grad():
                    out = self._model(x)
                    if isinstance(out, torch.Tensor):
                        return out.cpu().numpy()
            except Exception:
                # fallback to feature-vector based models
                pass

            feats = [_feature_vector(compute_features(s)) for s in sequences]
            x = torch.tensor(feats, dtype=torch.float32)
            if device is not None:
                x = x.to(device)
            with torch.no_grad():
                out = self._model(x)
                if isinstance(out, torch.Tensor):
                    return out.cpu().numpy()
            return None
        except Exception as e:
            logger.warning(f"Torch prediction failed: {e}")
            return None


class EnsembleTastePredictor:
    """
    Ensemble predictor combining CNN + Transformer models.
    Loads ensemble_config.pt which contains paths to both models and their weights.
    Documented as "Macro F1 = 0.986" historically, but that number was measured on a
    leaked test set (see semi_supervised_learning.py's leakage fix and
    ESM2SeparateTastePredictor's docstring). This model's true held-out performance
    was never re-measured after the leak was found; it is kept only as a fallback if
    ESM2SeparateTastePredictor (the honestly-validated, now-primary model) fails to load.

    Thresholds: kokumi=0.75, umami=0.35, bitter=0.45
    """
    def __init__(self):
        self._cnn_model = None
        self._trans_model = None
        self._weights = {"cnn": 0.5, "transformer": 0.5}
        self._max_len = 64
        self._loaded = False
        self._thresholds = {"kokumi": 0.75, "umami": 0.35, "bitter": 0.45, "sweet": 0.45}
        self._device = None

    def _resolve_device(self):
        try:
            import torch

            if torch.cuda.is_available():
                return torch.device("cuda:0")
        except Exception:
            pass
        return None

    def load_ensemble(self, config_path: Path) -> bool:
        """Load ensemble config + both models from ensemble_config.pt."""
        try:
            import torch
            import sys

            config = torch.load(config_path, map_location="cpu", weights_only=False)
            self._weights = config.get("weights", {"cnn": 0.5, "transformer": 0.5})
            self._max_len = config.get("max_len", 64)
            self._device = self._resolve_device()

            # Models are stored in the same directory as ensemble_config.pt
            model_dir = config_path.parent

            # Ensure the project root is in sys.path so pickled classes can be resolved
            # Models were pickled with 'backend.models.transformer_peptide.train_cnn.SimpleCNN'
            project_root = model_dir.parent.parent.parent  # backend/models/transformer_peptide/ → project_root
            if str(project_root) not in sys.path:
                sys.path.insert(0, str(project_root))

            prefer_candidate = os.environ.get("SWEET_CANDIDATE_MODEL", "").strip() == "1"

            # Prefer the stable legacy checkpoints unless the sweet candidate is explicitly requested.
            cnn_path = model_dir / "torch_taste_model_cnn.pt"
            if prefer_candidate and (model_dir / "torch_taste_model_cnn_sweet_candidate.pt").exists():
                cnn_path = model_dir / "torch_taste_model_cnn_sweet_candidate.pt"
            self._cnn_model = torch.load(cnn_path, map_location="cpu", weights_only=False)
            if self._device is not None:
                self._cnn_model = self._cnn_model.to(self._device)
            self._cnn_model.eval()

            trans_path = model_dir / "torch_taste_model_transformer.pt"
            if prefer_candidate and (model_dir / "torch_taste_model_transformer_sweet_candidate.pt").exists():
                trans_path = model_dir / "torch_taste_model_transformer_sweet_candidate.pt"
            self._trans_model = torch.load(trans_path, map_location="cpu", weights_only=False)
            if self._device is not None:
                self._trans_model = self._trans_model.to(self._device)
            self._trans_model.eval()

            threshold_path = model_dir / ("taste_thresholds_sweet_candidate.json" if prefer_candidate else "taste_thresholds.json")
            if threshold_path.exists():
                try:
                    with open(threshold_path) as fh:
                        payload = json.load(fh)
                    thresholds = payload.get("thresholds", {})
                    for key in self._thresholds:
                        if key in thresholds:
                            self._thresholds[key] = float(thresholds[key])
                    logger.info(f"Loaded calibrated thresholds from {threshold_path}")
                except Exception as exc:
                    logger.warning(f"Could not load calibrated thresholds: {exc}")

            self._loaded = True
            logger.info(
                f"Ensemble loaded: CNN weight={self._weights['cnn']}, "
                f"Transformer weight={self._weights['transformer']}, max_len={self._max_len}, "
                f"device={self._device.type if self._device is not None else 'cpu'}"
            )
            return True
        except Exception as e:
            logger.warning(f"Could not load ensemble: {e}")
            return False

    def predict(self, sequences: List[str]) -> Optional[np.ndarray]:
        """
        Predict taste probabilities for a list of sequences.
        Returns numpy array of shape (len(sequences), n) with [kokumi, umami, bitter, sweet] probs when available.
        """
        if not self._loaded or self._cnn_model is None or self._trans_model is None:
            return None
        try:
            import torch
            from models.transformer_peptide.model import encode_sequence

            all_probs = []
            with torch.no_grad():
                for seq in sequences:
                    x = encode_sequence(str(seq), max_len=self._max_len)
                    x = torch.tensor(x, dtype=torch.long).unsqueeze(0)
                    if self._device is not None:
                        x = x.to(self._device)

                    cnn_logits = self._cnn_model(x)
                    trans_logits = self._trans_model(x)

                    # Weighted average of logits
                    ensemble_logits = (
                        self._weights["cnn"] * cnn_logits +
                        self._weights["transformer"] * trans_logits
                    )

                    probs = torch.sigmoid(ensemble_logits).cpu().numpy()[0]
                    cnn_probs = torch.sigmoid(cnn_logits).cpu().numpy()[0]
                    trans_probs = torch.sigmoid(trans_logits).cpu().numpy()[0]
                    # Mean absolute disagreement between the two sub-models — appended
                    # as an extra column so predict_single() can derive a real
                    # per-prediction confidence instead of the old max(blended_prob),
                    # which looks confident even when the two models actively disagree
                    # (e.g. CNN=0.9/Transformer=0.1 blends to 0.5, not obviously
                    # "uncertain" by max-prob alone, but the disagreement itself is
                    # a known proxy for the input being unlike the training distribution).
                    disagreement = float(np.mean(np.abs(cnn_probs - trans_probs)))
                    all_probs.append(np.concatenate([probs, [disagreement]]))

            return np.array(all_probs)
        except Exception as e:
            logger.warning(f"Ensemble prediction failed: {e}")
            return None

    def predict_single(self, sequence: str) -> Optional[Dict[str, float]]:
        """Predict taste probabilities for a single sequence with threshold flags."""
        result = self.predict([sequence])
        if result is None:
            return None
        # predict() appends CNN/Transformer disagreement as the last column (see there) —
        # strip it off before applying the original kokumi/umami/bitter/[sweet] indexing,
        # which assumes the raw model output shape (currently 3: kokumi, umami, bitter).
        full = result[0]
        disagreement = float(full[-1])
        probs = full[:-1]
        if len(probs) > 3:
            sweet_prob = float(probs[3])
        elif _sweet_model and _sweet_model._trained:
            sweet_prob = float(score_sweet(sequence, ml_model=_sweet_model)["sweet_score"])
        else:
            sweet_prob = float(score_sweet(sequence)["sweet_score"])
        # Real per-prediction confidence: how much the CNN and Transformer sub-models
        # agree, not just how far the blended probability sits from 0.5 (the old
        # max(probs) approach looks confident even when the two models actively
        # disagree, e.g. CNN=0.9/Transformer=0.1 blends to a "neutral" 0.5 that isn't
        # obviously low-confidence by max-prob alone — disagreement makes that explicit).
        confidence = max(0.0, min(1.0, 1.0 - disagreement))
        return {
            "kokumi_prob": float(probs[0]),
            "umami_prob": float(probs[1]),
            "bitter_prob": float(probs[2]),
            "sweet_prob": sweet_prob,
            "kokumi_flag": bool(probs[0] > self._thresholds["kokumi"]),
            "umami_flag": bool(probs[1] > self._thresholds["umami"]),
            "bitter_flag": bool(probs[2] > self._thresholds["bitter"]),
            "sweet_flag": bool(sweet_prob > self._thresholds["sweet"]),
            "confidence": confidence,
            "ensemble_disagreement": round(disagreement, 4),
        }


class ESM2SeparateTastePredictor:
    """
    Three independent binary classifiers (kokumi/umami/bitter) on frozen ESM2
    embeddings fused with the canonical 15-dim literature feature vector, trained
    separately per task rather than as one shared multi-output head.

    Replaces EnsembleTastePredictor as the highest-priority model: that ensemble's
    documented "Macro F1 = 0.986" was measured on a leaked test set (the deployed
    torch_taste_model_cnn.pt/torch_taste_model_transformer.pt were trained on data
    that included the literal test sequences — see semi_supervised_learning.py).
    This model's honest, leakage-free test Macro F1 is ~0.68 (kokumi ~0.51-0.54,
    umami ~0.73-0.78, bitter ~0.76-0.77) — lower than the old claimed number, but
    actually measured against data the model never saw, unlike the old one.
    """

    def __init__(self):
        self._esm_model = None
        self._alphabet = None
        self._device = None
        self._classifiers: Dict[str, Any] = {}
        self._norm: Dict[str, tuple] = {}
        self._thresholds: Dict[str, float] = {}
        self._loaded = False
        # run_grid_optimisation() evaluates conditions concurrently via
        # ThreadPoolExecutor, and each worker thread ends up calling
        # predict_single() on this SAME shared model instance. Concurrent CUDA
        # forward passes through one shared PyTorch module with varying input
        # shapes are not safe without synchronization -- this surfaced as
        # intermittent "tensor size mismatch" errors during real optimization
        # runs (never during single, unthreaded simulations), silently falling
        # back to a worse model for the affected calls rather than crashing.
        self._lock = threading.Lock()

    def load(self, manifest_path: Path) -> bool:
        try:
            import torch
            import esm as esm_lib
            from models.transformer_peptide.train_esm_classifier_separate import SingleTaskClassifier

            manifest = torch.load(manifest_path, map_location="cpu", weights_only=False)
            model_dir = manifest_path.parent

            self._device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
            self._esm_model, self._alphabet = getattr(esm_lib.pretrained, manifest["esm_model"])()
            self._esm_model.eval()
            self._esm_model.to(self._device)

            for label, ckpt_name in manifest["checkpoints"].items():
                ckpt = torch.load(model_dir / ckpt_name, map_location="cpu", weights_only=False)
                clf = SingleTaskClassifier(ckpt["esm_dim"], ckpt["lit_dim"])
                clf.load_state_dict(ckpt["state_dict"])
                clf.eval()
                clf.to(self._device)
                self._classifiers[label] = clf
                self._norm[label] = (ckpt["mu"], ckpt["sigma"])
                self._thresholds[label] = ckpt["threshold"]

            self._loaded = True
            logger.info(
                f"Loaded ESM2-separate taste predictor (honest test macro F1="
                f"{manifest.get('test_macro_f1', 'unknown')}) on {self._device}"
            )
            return True
        except Exception as exc:
            logger.warning(f"Could not load ESM2-separate taste predictor: {exc}")
            self._loaded = False
            return False

    def predict_single(self, sequence: str) -> Optional[Dict[str, float]]:
        if not self._loaded:
            return None
        try:
            import torch

            # Serialize the whole forward pass: concurrent threads (e.g.
            # run_grid_optimisation's ThreadPoolExecutor workers) must not call
            # into the same ESM2 model / CUDA context at the same time -- see
            # the lock's definition in __init__ for the bug this fixes.
            with self._lock:
                batch_converter = self._alphabet.get_batch_converter()
                _, _, tokens = batch_converter([("s", sequence)])
                tokens = tokens.to(self._device)
                with torch.no_grad():
                    out = self._esm_model(tokens, repr_layers=[12])
                reps = out["representations"][12]
                esm_vec = reps[0, 1:1 + len(sequence)].mean(dim=0).cpu().numpy()

                feats = compute_features(sequence)
                lit_vec = np.array(_feature_vector(feats), dtype=np.float32)

                probs = {}
                for label in ("kokumi", "umami", "bitter"):
                    mu, sigma = self._norm[label]
                    x = np.concatenate([esm_vec, lit_vec])
                    x_n = (x - mu) / sigma
                    clf = self._classifiers[label]
                    with torch.no_grad():
                        logit = clf(torch.tensor(x_n, dtype=torch.float32).unsqueeze(0).to(self._device))
                    probs[label] = float(torch.sigmoid(logit).cpu().item())

            margins = [abs(probs[l] - self._thresholds[l]) for l in ("kokumi", "umami", "bitter")]
            confidence = max(0.0, min(1.0, sum(margins) / len(margins) * 2))

            return {
                "kokumi_prob": probs["kokumi"],
                "umami_prob": probs["umami"],
                "bitter_prob": probs["bitter"],
                "kokumi_flag": probs["kokumi"] > self._thresholds["kokumi"],
                "umami_flag": probs["umami"] > self._thresholds["umami"],
                "bitter_flag": probs["bitter"] > self._thresholds["bitter"],
                "confidence": confidence,
            }
        except Exception as exc:
            logger.warning(f"ESM2-separate prediction failed for sequence: {exc}")
            return None


# Decision thresholds the platform's downstream rules (objective, critic, scorecard, fractionation,
# report charts) were written against. taste_v2 probabilities are re-anchored to these so that a v2
# score equal to its own validated threshold reads as exactly the legacy threshold (monotone, so
# rankings and AUCs are unchanged).
LEGACY_DECISION_THRESHOLDS = {"kokumi": 0.75, "umami": 0.35, "bitter": 0.45, "sweet": 0.45}


def _anchor(p: float, thr_new: float, thr_old: float) -> float:
    """Piecewise-linear monotone map [0,1]->[0,1] sending thr_new to thr_old (0->0, 1->1)."""
    if p <= thr_new:
        return p * (thr_old / thr_new) if thr_new > 0 else 0.0
    return thr_old + (p - thr_new) * (1.0 - thr_old) / max(1e-9, 1.0 - thr_new)


def decision_thresholds() -> Dict[str, float]:
    """Decision thresholds in the scale of the scores score_peptide() returns."""
    return dict(LEGACY_DECISION_THRESHOLDS)


class TasteV2Predictor:
    """
    v2 taste classifiers (scripts/train_taste_v2.py): ESM2-650M mean embeddings + literature
    features -> one regularised model per taste, trained with background (true-unlabeled) and
    benchmark negatives on similarity-grouped splits. Highest-priority scorer.

    Outputs are class-balanced probabilities: monotone and good for ranking/calibration against
    the background table, but not literal frequencies.
    """

    def __init__(self):
        self._esm = None
        self._conv = None
        self._device = None
        self._layers: List[int] = []
        self._tasks: Dict[str, Dict[str, Any]] = {}
        self._loaded = False
        self._lock = threading.Lock()
        self.metrics: Dict[str, Any] = {}

    def load(self, model_dir: Path) -> bool:
        try:
            import joblib
            import torch
            import esm as esm_lib

            manifest = json.loads((model_dir / "manifest.json").read_text())
            self._device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
            model, alphabet = getattr(esm_lib.pretrained, manifest["esm_model"])()
            model.eval().to(self._device)
            if self._device.type == "cuda":
                model.half()
            self._esm, self._conv = model, alphabet.get_batch_converter()
            for task, info in manifest["tasks"].items():
                bundle = joblib.load(model_dir / info["file"])
                self._tasks[task] = {**bundle, "threshold": float(info["threshold"])}
            self._layers = sorted({int(b["layer"]) for b in self._tasks.values()})
            mfile = model_dir / "metrics.json"
            if mfile.exists():
                self.metrics = json.loads(mfile.read_text())
            self._loaded = bool(self._tasks)
            return self._loaded
        except Exception as exc:
            logger.warning(f"Could not load taste v2 predictor: {exc}")
            self._loaded = False
            return False

    def embed(self, sequences: List[str]) -> Optional[np.ndarray]:
        """Mean-pooled ESM-2 embeddings (first used layer) for visualisation; None when not loaded."""
        if not self._loaded:
            return None
        import torch
        layer = self._layers[0]
        rows = []
        with self._lock:
            for seq in sequences:
                seq = seq.upper()
                _, _, toks = self._conv([("s", seq)])
                with torch.no_grad():
                    reps = self._esm(toks.to(self._device), repr_layers=[layer])["representations"]
                rows.append(reps[layer][0, 1:1 + len(seq)].float().mean(0).cpu().numpy())
        return np.vstack(rows)

    def predict_single(self, sequence: str) -> Optional[Dict[str, float]]:
        if not self._loaded:
            return None
        try:
            import torch
            seq = sequence.upper()
            lit = np.array(_feature_vector(compute_features(seq)), dtype=np.float32)
            with self._lock:
                _, _, toks = self._conv([("s", seq)])
                with torch.no_grad():
                    reps = self._esm(toks.to(self._device), repr_layers=self._layers)["representations"]
                emb = {l: reps[l][0, 1:1 + len(seq)].float().mean(0).cpu().numpy() for l in self._layers}
            out: Dict[str, float] = {}
            margins = []
            for task, b in self._tasks.items():
                x = np.concatenate([emb[int(b["layer"])], lit]).reshape(1, -1)
                from modules.taste.chem_fusion import bundle_proba
                p = float(bundle_proba(b, x, [seq])[0])
                out[f"{task}_prob_raw"] = p
                out[f"{task}_prob"] = _anchor(p, b["threshold"], LEGACY_DECISION_THRESHOLDS.get(task, 0.5))
                out[f"{task}_flag"] = p > b["threshold"]
                margins.append(min(1.0, abs(p - b["threshold"]) / max(b["threshold"], 1.0 - b["threshold"])))
            out["confidence"] = round(0.9 * float(np.mean(margins)) if margins else 0.0, 4)
            return out
        except Exception as exc:
            logger.warning(f"Taste v2 prediction failed: {exc}")
            return None


class NeuralTastePredictor:
    """CNN or Transformer encoder (sequence only, no protein language model), one binary model per taste, retrained on the clean split
    (scripts/benchmark_neural.py, Table S7 of the peptide paper). Each task is the average of three seeds; the operating threshold was chosen on validation only.
    Selected with TASTE_MODEL=cnn or TASTE_MODEL=transformer. Outputs are ranking scores, like the default model's."""

    def __init__(self, kind: str):
        self.kind = kind
        self._tasks: Dict[str, Dict[str, Any]] = {}
        self._loaded = False
        self._lock = threading.Lock()

    def load(self, model_dir: Path) -> bool:
        try:
            import torch
            from modules.taste.neural_nets import build
            for f in sorted(model_dir.glob(f"*_{self.kind}.pt")):
                ck = torch.load(f, map_location="cpu", weights_only=False)
                nets = []
                for sd in ck["states"]:
                    n = build(ck["kind"], ck["width"])
                    n.load_state_dict(sd)
                    nets.append(n.eval())
                self._tasks[ck["task"]] = {"nets": nets, "threshold": float(1 / (1 + np.exp(-ck["threshold_logit"])))}
            self._loaded = bool(self._tasks)
            return self._loaded
        except Exception as exc:
            logger.warning(f"Could not load neural taste models ({self.kind}): {exc}")
            self._loaded = False
            return False

    def predict_single(self, sequence: str) -> Optional[Dict[str, float]]:
        if not self._loaded:
            return None
        try:
            import torch
            from modules.taste.neural_nets import encode
            x = encode([sequence.upper()])
            out: Dict[str, float] = {}
            margins = []
            with self._lock, torch.no_grad():
                for task, b in self._tasks.items():
                    p = float(np.mean([1 / (1 + np.exp(-float(n(x)[0]))) for n in b["nets"]]))
                    out[f"{task}_prob_raw"] = p
                    out[f"{task}_prob"] = _anchor(p, b["threshold"], LEGACY_DECISION_THRESHOLDS.get(task, 0.5))
                    out[f"{task}_flag"] = p > b["threshold"]
                    margins.append(min(1.0, abs(p - b["threshold"]) / max(b["threshold"], 1.0 - b["threshold"])))
            out["confidence"] = round(0.9 * float(np.mean(margins)) if margins else 0.0, 4)
            return out
        except Exception as exc:
            logger.warning(f"Neural taste prediction failed: {exc}")
            return None


class SklearnTasteModels:
    """
    Lightweight sklearn RandomForest classifiers trained on seed peptide CSVs.
    One model per taste class: kokumi, umami, bitter, sweet.

    B5 fix: cross-class negatives added during training.
    - Kokumi model: kokumi=1, umami+bitter=0
    - Umami model: umami=1, kokumi+bitter=0
    - Bitter model: bitter=1, kokumi+umami=0
    - Sweet model: sweet=1, kokumi+umami+bitter=0
    All models use the canonical 15-dim _feature_vector from peptide_features.py.
    """
    def __init__(self):
        self.kokumi_model = None
        self.umami_model = None
        self.bitter_model = None
        self.sweet_model = None
        self._trained = False

    def train(self, data_dir: Path) -> bool:
        try:
            from sklearn.ensemble import RandomForestClassifier

            def load_csv_features(fname) -> List[List[float]]:
                """Load peptide sequences from CSV and compute 15-dim feature vectors."""
                path = data_dir / fname
                if not path.exists():
                    return []
                features = []
                with open(path) as f:
                    reader = csv.DictReader(f)
                    for row in reader:
                        try:
                            seq = row.get("sequence", "").strip().upper()
                            if not seq or len(seq) < 2:
                                continue
                            feats = compute_features(seq)
                            features.append(_feature_vector(feats))  # 15-dim canonical
                        except Exception:
                            continue
                return features

            # Load all class feature sets
            kokumi_feats = load_csv_features("known_kokumi_peptides.csv")
            umami_feats = load_csv_features("known_umami_peptides.csv")
            bitter_feats = load_csv_features("known_bitter_peptides.csv")
            sweet_feats = load_csv_features("known_sweet_peptides.csv")

            def train_model(pos_feats, neg_feats_list, name):
                """
                Train binary classifier with positives (label=1) and cross-class negatives (label=0).
                neg_feats_list: list of feature arrays from other classes.
                """
                if len(pos_feats) < 3:
                    logger.warning(f"Not enough positive data to train {name} model ({len(pos_feats)} samples)")
                    return None

                X = list(pos_feats)
                y = [1] * len(pos_feats)

                # Add cross-class negatives
                for neg_feats in neg_feats_list:
                    X.extend(neg_feats)
                    y.extend([0] * len(neg_feats))

                if len(X) < 5:
                    logger.warning(f"Not enough total data to train {name} model ({len(X)} samples)")
                    return None

                clf = RandomForestClassifier(
                    n_estimators=50, random_state=42, class_weight="balanced", n_jobs=1
                )
                clf.fit(X, y)
                n_pos = sum(y)
                n_neg = len(y) - n_pos
                logger.info(f"Trained {name} RF model: {n_pos} positives, {n_neg} negatives (cross-class)")
                return clf

            # B5 fix: each model trained with cross-class negatives
            self.kokumi_model = train_model(
                kokumi_feats, [umami_feats, bitter_feats], "kokumi"
            )
            self.umami_model = train_model(
                umami_feats, [kokumi_feats, bitter_feats], "umami"
            )
            self.bitter_model = train_model(
                bitter_feats, [kokumi_feats, umami_feats], "bitter"
            )
            self.sweet_model = train_model(
                sweet_feats, [kokumi_feats, umami_feats, bitter_feats], "sweet"
            )
            self._trained = True
            return True
        except ImportError:
            logger.warning("scikit-learn not available; using rules-only scoring")
            return False
        except Exception as e:
            logger.warning(f"sklearn training failed: {e}")
            return False


# Global model instances
_sklearn_models: Optional[SklearnTasteModels] = None
_torch_model: Optional[TorchTastePredictor] = None
_ensemble_model: Optional[EnsembleTastePredictor] = None
_esm_separate_model: Optional[ESM2SeparateTastePredictor] = None
_taste_v2_model: Optional[TasteV2Predictor] = None
_neural_models: Dict[str, NeuralTastePredictor] = {}
_selected_model: Optional[str] = None            # None: read TASTE_MODEL (default "esm2")
TASTE_MODELS = {
    "esm2": "ESM-2 650M embeddings + 15 literature features + logistic regression (default; the model the whole audit was run on)",
    "cnn": "convolutional network on the amino-acid sequence (no protein language model; runs without a GPU)",
    "transformer": "Transformer encoder on the amino-acid sequence (no protein language model)",
}


def active_taste_model() -> str:
    return (_selected_model or os.environ.get("TASTE_MODEL", "esm2")).strip().lower()


def set_taste_model(name: str) -> str:
    """Choose the taste model at run time. Clears the score cache so earlier scores are not reused."""
    global _selected_model
    name = name.strip().lower()
    if name not in TASTE_MODELS:
        raise ValueError(f"unknown taste model {name!r}; choose one of {sorted(TASTE_MODELS)}")
    if name != "esm2" and not (_neural_models.get(name) and _neural_models[name]._loaded):
        raise ValueError(f"taste model {name!r} is not loaded (run scripts/benchmark_neural.py to create models/neural_baselines)")
    _selected_model = name
    with _SCORE_CACHE_LOCK:
        _SCORE_CACHE.clear()
    return name
_sweet_model: Optional[SweetTasteModel] = None


def initialize_models(data_dir: Path, torch_model_path: Optional[Path] = None) -> None:
    global _sklearn_models, _torch_model, _ensemble_model, _esm_separate_model, _sweet_model, _taste_v2_model
    with _SCORE_CACHE_LOCK:
        _SCORE_CACHE.clear()
    _sklearn_models = SklearnTasteModels()
    _sklearn_models.train(data_dir)

    backend_root = Path(__file__).resolve().parent.parent.parent
    sweet_model_path = backend_root / "models" / "transformer_peptide" / "sweet_model.joblib"
    _sweet_model = SweetTasteModel()
    if sweet_model_path.exists():
        try:
            _sweet_model = SweetTasteModel.load(sweet_model_path)
            logger.info(f"Loaded dedicated sweet model from {sweet_model_path}")
        except Exception as exc:
            logger.warning(f"Could not load sweet model from {sweet_model_path}: {exc}")
    if not _sweet_model._trained:
        if _sweet_model.fit(data_dir):
            try:
                _sweet_model.save(sweet_model_path)
                logger.info(f"Trained and saved dedicated sweet model to {sweet_model_path}")
            except Exception as exc:
                logger.warning(f"Sweet model trained but could not be saved: {exc}")
        else:
            logger.warning("Dedicated sweet model could not be trained; falling back to heuristic sweet scoring")

    # Highest priority: v2 classifiers trained with true negatives (see TasteV2Predictor)
    _taste_v2_model = TasteV2Predictor()
    v2_dir = Path(os.environ.get("TASTE_V2_DIR") or backend_root / "models" / "taste_v2")
    if os.environ.get("TASTE_V2_DISABLE") == "1":
        logger.info("taste v2 disabled by TASTE_V2_DISABLE=1")
    elif (v2_dir / "manifest.json").exists():
        _taste_v2_model.load(v2_dir)
    else:
        logger.warning(f"Taste v2 models not found at {v2_dir}; falling back to v1 scorers")

    # Optional models the user can choose (TASTE_MODEL=cnn|transformer)
    for kind in ("cnn", "transformer"):
        nm = NeuralTastePredictor(kind)
        if (backend_root / "models" / "neural_baselines").exists():
            nm.load(backend_root / "models" / "neural_baselines")
        _neural_models[kind] = nm

    # Next: ESM2-separate model (v1), the best honestly-validated option
    # (see ESM2SeparateTastePredictor docstring — the old ensemble's claimed F1 was
    # measured on leaked data; this one's ~0.68 macro F1 is measured correctly).
    _esm_separate_model = ESM2SeparateTastePredictor()
    esm_manifest = backend_root / "models" / "transformer_peptide" / "esm_separate_ensemble_config.pt"
    if esm_manifest.exists():
        _esm_separate_model.load(esm_manifest)
    else:
        logger.warning(f"ESM2-separate model manifest not found at {esm_manifest}")

    # Second priority: old CNN+Transformer ensemble, kept as a fallback in case the
    # ESM2 model (needs the `esm` package + a CUDA-capable or tolerant CPU) fails to load.
    _ensemble_model = EnsembleTastePredictor()
    # multitaste_model.py is at backend/modules/taste/ → go up 3 levels to backend/
    ensemble_config = backend_root / "models" / "transformer_peptide" / "ensemble_config.pt"
    if ensemble_config.exists():
        _ensemble_model.load_ensemble(ensemble_config)
    else:
        logger.warning(f"Ensemble config not found at {ensemble_config}")

    # Fallback to single torch model
    _torch_model = TorchTastePredictor()
    if torch_model_path and torch_model_path.exists():
        _torch_model.load_weights(torch_model_path)


def get_model_status() -> Dict[str, object]:
    """Return a compact status snapshot for reporting/debugging."""
    return {
        "taste_v2_loaded": bool(_taste_v2_model and _taste_v2_model._loaded),
        "taste_model_selected": active_taste_model(),
        "taste_models_available": ["esm2"] + [k for k, m in _neural_models.items() if m._loaded],
        "esm_separate_loaded": bool(_esm_separate_model and _esm_separate_model._loaded),
        "ensemble_loaded": bool(_ensemble_model and _ensemble_model._loaded),
        "sklearn_trained": bool(_sklearn_models and _sklearn_models._trained),
        "sweet_trained": bool(_sweet_model and _sweet_model._trained),
        "torch_loaded": bool(_torch_model and _torch_model._loaded),
        "esm_separate_device": (
            _esm_separate_model._device.type if _esm_separate_model and _esm_separate_model._device is not None else "cpu"
        ),
        "ensemble_device": (
            _ensemble_model._device.type if _ensemble_model and _ensemble_model._device is not None else "cpu"
        ),
        "torch_device": (
            _torch_model._device.type if _torch_model and _torch_model._device is not None else "cpu"
        ),
    }


def _get_ensemble_probs(sequence: str) -> Optional[Dict[str, float]]:
    """Get the best-available ML prediction for a single peptide, or None if neither
    model is available. ESM2-separate (honestly validated, ~0.68 macro F1) takes
    priority over the old CNN+Transformer ensemble (claimed 0.986, but measured on
    leaked data — see ESM2SeparateTastePredictor docstring)."""
    sel = active_taste_model()
    if sel in ("cnn", "transformer") and _neural_models.get(sel) and _neural_models[sel]._loaded:
        result = _neural_models[sel].predict_single(sequence)
        if result is not None:
            return result
    if _taste_v2_model and _taste_v2_model._loaded:
        result = _taste_v2_model.predict_single(sequence)
        if result is not None:
            return result
    if _esm_separate_model and _esm_separate_model._loaded:
        result = _esm_separate_model.predict_single(sequence)
        if result is not None:
            return result
    if _ensemble_model and _ensemble_model._loaded:
        return _ensemble_model.predict_single(sequence)
    return None


def get_scoring_backend() -> str:
    """Name of the highest-priority scorer that is actually loaded."""
    sel = active_taste_model()
    if sel in ("cnn", "transformer") and _neural_models.get(sel) and _neural_models[sel]._loaded:
        return f"{sel}+rules"
    if _taste_v2_model and _taste_v2_model._loaded:
        return "taste_v2_esm2+rules"
    if _esm_separate_model and _esm_separate_model._loaded:
        return "esm2_separate+rules"
    if _ensemble_model and _ensemble_model._loaded:
        return "cnn_transformer_ensemble+rules"
    if _sklearn_models and _sklearn_models._trained:
        return "random_forest+rules"
    return "rules_only"


_SCORE_CACHE: Dict[tuple, TasteScores] = {}
_SCORE_CACHE_LOCK = threading.Lock()
_SCORE_CACHE_MAX = 50000


def score_peptide(
    sequence: str,
    nucleotide_level: float = 0.0,
    salt_pct: float = 0.0,
    source_type: str = "custom",
) -> TasteScores:
    """Cached wrapper: the same peptide is scored many times across grid conditions
    (and each ML call can be a GPU forward pass), so identical inputs reuse the result.
    The cache is cleared whenever models are (re)initialised."""
    if not re.fullmatch(r"[A-Za-z]+", sequence or ""):
        raise ValueError(f"cannot score {sequence!r}: only linear peptides written as one-letter amino-acid codes are supported "
                         "(cyclic peptides, cyclic dipeptides and other ring structures are out of scope; see docs/TASTE_SCOPE.md)")
    key = (active_taste_model(), sequence.upper(), round(float(nucleotide_level), 4), round(float(salt_pct), 4), source_type)
    with _SCORE_CACHE_LOCK:
        hit = _SCORE_CACHE.get(key)
    if hit is not None:
        return hit.model_copy(deep=True)
    scores = _score_peptide_uncached(sequence, nucleotide_level, salt_pct, source_type)
    with _SCORE_CACHE_LOCK:
        if len(_SCORE_CACHE) >= _SCORE_CACHE_MAX:
            _SCORE_CACHE.clear()
        _SCORE_CACHE[key] = scores
    return scores.model_copy(deep=True)


def _score_peptide_uncached(
    sequence: str,
    nucleotide_level: float = 0.0,
    salt_pct: float = 0.0,
    source_type: str = "custom",
) -> TasteScores:
    """
    Full hybrid taste scoring for a single peptide.
    Returns TasteScores with all sub-scores.
    All three scorers use the canonical 15-dim feature vector (B5 fix).

    Priority: Ensemble (CNN+Transformer) > sklearn RF > rules-only
    """
    # Try ensemble prediction first (highest accuracy on the existing 3-class stack)
    ensemble = _get_ensemble_probs(sequence)

    km = _sklearn_models.kokumi_model if _sklearn_models else None
    um = _sklearn_models.umami_model if _sklearn_models else None
    bm = _sklearn_models.bitter_model if _sklearn_models else None

    k = score_kokumi(sequence, ml_model=km)
    u = score_umami(sequence, nucleotide_level=nucleotide_level, ml_model=um)
    b = score_bitter(sequence, ml_model=bm)
    sw = score_sweet(sequence, ml_model=_sweet_model if _sweet_model and _sweet_model._trained else None)
    # If ensemble is available, use its probabilities to boost scores
    if ensemble:
        k_score = ensemble["kokumi_prob"]
        u_score = ensemble["umami_prob"]
        b_score = ensemble["bitter_prob"]
        if _sweet_model and _sweet_model._trained:
            sw_score = sw["sweet_score"]
        else:
            sw_score = ensemble.get("sweet_prob", sw["sweet_score"])
        ml_conf = ensemble["confidence"]
    else:
        k_score = k["kokumi_score"]
        u_score = u["umami_score"]
        b_score = b["bitter_score"]
        sw_score = sw["sweet_score"]
        ml_conf = max(k["ml_confidence"], u["ml_confidence"], b["ml_confidence"])

    s = score_synergy(
        kokumi=k_score, umami=u_score, bitter=b_score,
        nucleotide_level=nucleotide_level, salt_pct=salt_pct, source_type=source_type,
    )

    savoury = min(1.0,
        k_score * 0.35 +
        u_score * 0.35 +
        s["synergy_score"] * 0.20 -
        b_score * 0.10
    )

    return TasteScores(
        kokumi_score=k_score,
        casr_pharmacophore_score=k["casr_pharmacophore_score"],
        gamma_glutamyl_score=k["gamma_glutamyl_score"],
        mouthfulness_score=k["mouthfulness_score"],
        continuity_score=k["continuity_score"],
        umami_score=u_score,
        umami_enhancement_score=u["umami_enhancement_score"],
        bitter_score=b_score,
        sweet_score=sw_score,
        hard_bitter_flag=b["hard_bitter_flag"],
        synergy_score=s["synergy_score"],
        savoury_score=round(max(0.0, savoury), 3),
        ml_confidence=ml_conf,
    )
