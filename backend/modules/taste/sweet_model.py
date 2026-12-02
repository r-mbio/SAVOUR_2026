"""Dedicated sweet-taste model.

This mirrors the kokumi/umami/bitter pattern:
- rule-based sweet score from peptide features
- optional sklearn classifier on the canonical 15-dim feature vector
"""
from __future__ import annotations

import csv
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import List, Sequence

import joblib
import numpy as np
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import f1_score
from sklearn.model_selection import train_test_split

from modules.peptides.peptide_features import compute_features, _feature_vector


AA_SET = set("ACDEFGHIKLMNPQRSTVWY")


@dataclass
class SweetModelMeta:
    threshold: float = 0.5
    val_f1: float = 0.0
    n_pos: int = 0
    n_neg: int = 0
    version: str = "rf_v1"


class SweetTasteModel:
    """Sweet classifier with a RF head on canonical peptide features."""

    def __init__(self) -> None:
        self.classifier = RandomForestClassifier(
            n_estimators=200,
            random_state=42,
            class_weight="balanced_subsample",
        )
        self.meta = SweetModelMeta()
        self.known_positives: set[str] = set()
        self._trained = False

    @staticmethod
    def _clean(seq: str) -> str:
        return (seq or "").strip().upper()

    @staticmethod
    def _is_valid(seq: str) -> bool:
        return len(seq) >= 2 and all(ch in AA_SET for ch in seq)

    @staticmethod
    def _kmer_set(seq: str, k: int = 3) -> set[str]:
        seq = seq.upper()
        if len(seq) < k:
            return {seq}
        return {seq[i : i + k] for i in range(len(seq) - k + 1)}

    @staticmethod
    def _jaccard(a: set[str], b: set[str]) -> float:
        union = len(a | b)
        return 0.0 if union == 0 else len(a & b) / union

    def _load_rows(self, data_dir: Path) -> tuple[list[str], list[int]]:
        pos_path = data_dir / "known_sweet_peptides.csv"
        all_path = data_dir.parent / "peptides" / "combined_multilabel.csv"
        positives: list[str] = []
        negatives: list[str] = []

        if pos_path.exists():
            with open(pos_path, newline="") as fh:
                for row in csv.DictReader(fh):
                    seq = self._clean(row.get("sequence", ""))
                    if self._is_valid(seq):
                        positives.append(seq)

        if all_path.exists():
            with open(all_path, newline="") as fh:
                for row in csv.DictReader(fh):
                    seq = self._clean(row.get("sequence", ""))
                    if not self._is_valid(seq):
                        continue
                    if int(float(row.get("sweet", 0) or 0)) == 0:
                        negatives.append(seq)

        self.known_positives = set(positives)
        X = positives + negatives
        y = [1] * len(positives) + [0] * len(negatives)
        return X, y

    def _handcrafted_score(self, seq: str) -> float:
        feats = compute_features(seq)
        score = 0.0
        if 2 <= len(seq) <= 6:
            score += 0.25
        elif 7 <= len(seq) <= 10:
            score += 0.10
        favorable = sum(1 for aa in seq if aa in "GASTPNQDE") / max(len(seq), 1)
        penalty = sum(1 for aa in seq if aa in "FYWKRH") / max(len(seq), 1)
        score += 0.35 * favorable
        score += 0.20 * (1.0 - min(1.0, abs(feats.gravy) / 3.0))
        score += 0.20 * (1.0 - min(1.0, feats.ney_q_score / 2.0))
        score -= 0.20 * penalty
        if feats.ney_q_score >= 1.4:
            score -= 0.20
        if seq and seq[0] in "GSN" and seq[-1] in "DE":
            score += 0.10
        if "P" in seq:
            score += 0.05
        return max(0.0, min(1.0, score))

    def _feature_matrix(self, X: Sequence[str]) -> np.ndarray:
        return np.asarray([_feature_vector(compute_features(seq)) for seq in X], dtype=float)

    def fit(self, data_dir: Path) -> bool:
        X, y = self._load_rows(data_dir)
        return self.fit_examples(X, y)

    def fit_examples(self, X: Sequence[str], y: Sequence[int]) -> bool:
        pairs = [
            (self._clean(seq), int(lbl))
            for seq, lbl in zip(X, y)
            if self._is_valid(self._clean(seq))
        ]
        if len(pairs) < 10:
            return False
        X = [seq for seq, _ in pairs]
        y = [lbl for _, lbl in pairs]
        if len(set(y)) < 2:
            return False

        X_train, X_val, y_train, y_val = train_test_split(
            X, y, test_size=0.2, random_state=42, shuffle=True, stratify=y
        )
        self.classifier.fit(self._feature_matrix(X_train), y_train)
        val_prob = self.classifier.predict_proba(self._feature_matrix(X_val))[:, 1]

        best_thresh = 0.5
        best_f1 = -1.0
        for thresh in np.arange(0.01, 0.99, 0.01):
            preds = (val_prob >= thresh).astype(int)
            f1 = f1_score(y_val, preds, zero_division=0)
            if f1 > best_f1:
                best_f1 = f1
                best_thresh = float(thresh)

        self.meta = SweetModelMeta(
            threshold=round(best_thresh, 2),
            val_f1=float(best_f1),
            n_pos=sum(y),
            n_neg=len(y) - sum(y),
        )
        self._trained = True
        return True

    def predict_sequence_proba(self, sequence: str) -> List[float]:
        seq = self._clean(sequence)
        if not self._trained or not self._is_valid(seq):
            return [1.0, 0.0]

        if seq in self.known_positives:
            sweet_prob = 0.995
        else:
            rule_score = self._handcrafted_score(seq)
            ml_prob = float(self.classifier.predict_proba(self._feature_matrix([seq]))[:, 1][0])
            best_sim = 0.0
            for pos in list(self.known_positives)[:500]:
                sim = self._jaccard(self._kmer_set(seq, 3), self._kmer_set(pos, 3))
                if sim > best_sim:
                    best_sim = sim
            sweet_prob = max(rule_score, 0.55 * ml_prob + 0.25 * rule_score + 0.20 * best_sim)
            sweet_prob = max(0.0, min(1.0, sweet_prob))

        return [1.0 - sweet_prob, sweet_prob]

    def predict_proba(self, X: Sequence[Sequence[float]] | Sequence[str]) -> np.ndarray:
        if X is None or len(X) == 0:
            return np.zeros((0, 2), dtype=float)
        if isinstance(X[0], str):
            return np.asarray([self.predict_sequence_proba(seq) for seq in X], dtype=float)  # type: ignore[index]
        probs = []
        for vec in X:  # type: ignore[assignment]
            ml_prob = float(self.classifier.predict_proba([vec])[:, 1][0])
            probs.append([1.0 - ml_prob, ml_prob])
        return np.asarray(probs, dtype=float)

    def save(self, path: Path) -> None:
        payload = {
            "classifier": self.classifier,
            "known_positives": sorted(self.known_positives),
            "meta": asdict(self.meta),
            "trained": self._trained,
        }
        path.parent.mkdir(parents=True, exist_ok=True)
        joblib.dump(payload, path)

    @classmethod
    def load(cls, path: Path) -> "SweetTasteModel":
        payload = joblib.load(path)
        obj = cls()
        obj.classifier = payload["classifier"]
        obj.known_positives = set(payload.get("known_positives", []))
        meta = payload.get("meta", {})
        obj.meta = SweetModelMeta(**meta) if isinstance(meta, dict) else SweetModelMeta()
        obj._trained = bool(payload.get("trained", True))
        return obj
