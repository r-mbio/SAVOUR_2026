"""
SAVOUR — Explanation Engine
Deterministic template-based explanations with optional OpenAI enrichment.
"""
from __future__ import annotations
import logging
from typing import Dict, List, Optional
from core.config import get_settings

logger = logging.getLogger(__name__)


TEMPLATES = {
    "why_alcalase_aminopeptidase": (
        "Alcalase (subtilisin) is a broad-specificity serine endoprotease that rapidly generates "
        "a diverse peptide pool including kokumi-active acidic peptides. However, it can also release "
        "hydrophobic bitter peptides. Aminopeptidase N is added as a second step to trim hydrophobic "
        "N- and C-terminal residues, reducing bitterness while preserving kokumi/umami-active peptides. "
        "This sequential strategy is well-established for plant protein hydrolysates."
    ),
    "why_ph7": (
        "pH 7.0 is a compromise between Alcalase optimum (pH 8.0) and the exopeptidase follow-up optimum. "
        "It also minimises Maillard browning during hydrolysis and preserves glutamate/glutamine stability."
    ),
    "why_avoid_160c": (
        "At 160°C with reducing sugars present, acrylamide formation accelerates significantly "
        "(Arrhenius-driven above 120°C). CML/AGE formation and lysine loss also increase substantially. "
        "Temperatures of 120-140°C with controlled time are preferred for Maillard flavour development "
        "while limiting harmful contaminant formation."
    ),
    "kokumi_drivers": (
        "The top kokumi-active peptides are short acidic sequences (2-6 aa) with N-terminal glutamate "
        "or gamma-glutamyl character, compatible with the CaSR pharmacophore. "
        "Gamma-glutamyl peptides (γ-Glu-Val-Gly, γ-Glu-Cys-Gly/GSH) are the most potent CaSR agonists. "
        "Non-gamma-glutamyl acidic peptides (EEK, EEGSK) also contribute via alternative CaSR binding modes."
    ),
    "beany_drivers": (
        "Beany/grassy off-notes in soy and pea proteins are primarily driven by lipoxygenase (LOX)-catalysed "
        "oxidation of polyunsaturated fatty acids, generating hexanal, pentanal, 1-octen-3-ol, 2-pentylfuran, "
        "and methoxypyrazines. Heat pretreatment (>80°C, 10 min) before hydrolysis inactivates LOX and "
        "significantly reduces these off-notes."
    ),
}


def explain(topic: str, context: Optional[Dict] = None) -> str:
    """Return explanation for a given topic. Uses OpenAI if available, else templates."""
    template = TEMPLATES.get(topic, f"No template available for topic: {topic}")
    settings = get_settings()
    if not settings.llm_enabled:
        return template

    try:
        import openai
        client = openai.OpenAI(api_key=settings.openai_api_key)
        ctx_str = str(context) if context else ""
        prompt = (
            f"You are a food chemistry AI assistant for SAVOUR. "
            f"Explain the following topic in 2-3 sentences for a food scientist: {topic}. "
            f"Context: {ctx_str}. Base your answer on: {template}"
        )
        resp = client.chat.completions.create(
            model=settings.openai_model,
            messages=[{"role": "user", "content": prompt}],
            max_tokens=settings.openai_max_tokens,
            temperature=settings.openai_temperature,
        )
        return resp.choices[0].message.content.strip()
    except Exception as e:
        logger.warning(f"OpenAI explanation failed: {e}. Using template.")
        return template


def generate_summary(result, critic_output: Dict) -> str:
    tp = result.taste_profile
    sp = result.safety_profile
    summary = (
        f"Predicted taste profile: kokumi {tp.kokumi:.2f}, umami {tp.umami:.2f}, "
        f"bitter {tp.bitter:.2f}, sweet {tp.sweet:.2f}, beany {tp.beany:.2f}. "
        f"Safety grade: {sp.safety_grade.value} (overall risk {sp.overall_safety_risk:.2f}). "
    )
    if sp.blocked:
        summary += "⚠️ BLOCKED: High safety risk — not recommended for production. "
    if critic_output.get("concerns"):
        summary += f"Key concerns: {'; '.join(critic_output['concerns'][:2])}."
    return summary
