"""Brief → ABC family suggestions (phase 4, rule based + learned from history).

1. Rules: keyword → family with a weight (PerfumersWorld descriptors and
   their Indonesian translations at 1.0, customer mood words at ~0.6).
   Multi-word keywords match first and consume their words, so "kayu manis"
   (cinnamon → Spice) does not also count as "manis" (sweet → Vanilla).
2. Negation: "tidak terlalu manis", "not too sweet", "tanpa bunga" turn the
   matched keyword into an avoid signal for its families.
3. History: past consultations whose brief shares a word with this one vote
   for the families of the materials those customers liked. A word needs
   MIN_SUPPORT sessions before it counts.
"""

from __future__ import annotations

import re
from collections import defaultdict
from dataclasses import dataclass, field
from typing import Iterable, Sequence

NEGATORS = {
    "tidak", "tak", "bukan", "jangan", "gak", "ga", "nggak", "enggak", "kurang", "tanpa", "anti",
    "no", "not", "non", "without", "never", "less",
}
INTENSIFIERS = {"terlalu", "begitu", "banget", "sangat", "too", "very", "so", "that", "yang"}
# Indonesian clitics/suffixes stripped when the word itself is not a keyword
SUFFIXES = ("nya", "lah", "kah", "ku", "mu")
STOPWORDS = {
    "dan", "atau", "yang", "untuk", "dengan", "di", "ke", "dari", "ini", "itu", "agak", "sedikit",
    "aja", "saja", "mau", "ingin", "pengen", "suka", "parfum", "wangi", "aroma", "bau", "acara",
    "and", "or", "the", "a", "an", "for", "with", "of", "to", "in", "some", "bit", "like", "want",
    "perfume", "scent", "smell", *NEGATORS, *INTENSIFIERS,
}

LEARN_WEIGHT = 0.8
MIN_SUPPORT = 2


@dataclass(frozen=True)
class Rule:
    keyword: str
    family: str
    weight: float
    source: str = ""


@dataclass
class FamilyScore:
    code: str
    score: float = 0.0
    reasons: list[str] = field(default_factory=list)


@dataclass
class Suggestion:
    families: list[FamilyScore]
    avoid: list[FamilyScore]
    matched: list[str]
    negated: list[str]


def tokenize(text: str) -> list[str]:
    return re.findall(r"[a-z0-9]+(?:-[a-z0-9]+)*", text.lower())


def _normalise(token: str, vocab: set[str]) -> str:
    if token in vocab:
        return token
    # reduplication: bunga-bunga, buah-buahan, kayu-kayuan → first part
    if "-" in token:
        head = token.split("-")[0]
        if head in vocab:
            return head
    for suf in SUFFIXES:
        if token.endswith(suf) and token[: -len(suf)] in vocab:
            return token[: -len(suf)]
    return token


@dataclass(frozen=True)
class Match:
    keyword: str
    start: int
    negated: bool


def match_keywords(text: str, keywords: Iterable[str]) -> list[Match]:
    """Longest-first phrase matching over tokens, with negation scope."""
    phrases = sorted({tuple(tokenize(k)) for k in keywords if tokenize(k)}, key=len, reverse=True)
    vocab = {w for p in phrases for w in p}
    tokens = [_normalise(t, vocab) for t in tokenize(text)]
    used = [False] * len(tokens)
    found: list[Match] = []
    for phrase in phrases:
        n = len(phrase)
        for i in range(len(tokens) - n + 1):
            if any(used[i : i + n]) or tuple(tokens[i : i + n]) != phrase:
                continue
            for j in range(i, i + n):
                used[j] = True
            # negated if a negator sits right before, optionally with "terlalu"/"too" between
            k = i - 1
            while k >= 0 and tokens[k] in INTENSIFIERS:
                k -= 1
            negated = k >= 0 and tokens[k] in NEGATORS and i - k <= 3
            found.append(Match(" ".join(phrase), i, negated))
    return sorted(found, key=lambda m: m.start)


def content_words(text: str) -> set[str]:
    """Words used for learning from history (no stopwords, len ≥ 3)."""
    return {t for t in tokenize(text) if len(t) >= 3 and t not in STOPWORDS}


@dataclass(frozen=True)
class PastSession:
    brief: str
    liked_families: Sequence[str]  # one entry per liked material (repeats count)


def suggest(
    brief: str,
    rules: Sequence[Rule],
    history: Sequence[PastSession] = (),
    family_names: dict[str, str] | None = None,
    limit: int = 5,
) -> Suggestion:
    names = family_names or {}
    by_kw: dict[str, list[Rule]] = defaultdict(list)
    for r in rules:
        by_kw[" ".join(tokenize(r.keyword))].append(r)
    matches = match_keywords(brief, by_kw)

    scores: dict[str, FamilyScore] = {}

    def bump(code: str, delta: float, reason: str) -> None:
        fs = scores.setdefault(code, FamilyScore(code))
        fs.score += delta
        fs.reasons.append(reason)

    for m in matches:
        for r in by_kw[m.keyword]:
            label = f"{r.family} {names.get(r.family, '')}".strip()
            if m.negated:
                bump(r.family, -r.weight, f"“{m.keyword}” dihindari → {label}")
            else:
                bump(r.family, r.weight, f"“{m.keyword}” → {label}")

    # history: sessions sharing a content word with this brief
    words = content_words(brief) - {w for m in matches if m.negated for w in m.keyword.split()}
    for w in sorted(words):
        sessions = [s for s in history if w in content_words(s.brief) and s.liked_families]
        if len(sessions) < MIN_SUPPORT:
            continue
        counts: dict[str, int] = defaultdict(int)
        for s in sessions:
            for f in s.liked_families:
                counts[f] += 1
        total = sum(counts.values())
        for code, c in counts.items():
            share = c / total
            if share < 0.15:
                continue
            bump(
                code,
                LEARN_WEIGHT * share,
                f"riwayat: {len(sessions)} sesi dengan kata “{w}” menyukai "
                f"{code} {names.get(code, '')}".strip() + f" ({round(share * 100)}%)",
            )

    ranked = sorted(scores.values(), key=lambda s: (-s.score, s.code))
    return Suggestion(
        families=[s for s in ranked if s.score > 0][:limit],
        avoid=sorted((s for s in ranked if s.score < 0), key=lambda s: s.score),
        matched=[m.keyword for m in matches if not m.negated],
        negated=[m.keyword for m in matches if m.negated],
    )


@dataclass(frozen=True)
class MaterialStat:
    material_id: int
    liked: int
    disliked: int
    score_sum: int
    score_n: int

    @property
    def rank(self) -> float:
        """Laplace-smoothed like rate plus a small nudge from the 1–5 score,
        so a material liked 1/1 does not outrank one liked 8/10."""
        rate = (self.liked + 1) / (self.liked + self.disliked + 2)
        avg = self.score_sum / self.score_n if self.score_n else 3.0
        return rate + 0.05 * (avg - 3)
