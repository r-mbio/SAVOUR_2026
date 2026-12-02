"""
SAVOUR — Report Writer
Generates markdown and HTML reports from simulation results.
"""
from __future__ import annotations
from typing import Optional
from core.schemas import SimulationResult, OptimisationResult, DOEPlan, ReportResult
import datetime


def generate_report(
    sim: SimulationResult,
    opt: Optional[OptimisationResult] = None,
    doe: Optional[DOEPlan] = None,
    fmt: str = "markdown",
) -> ReportResult:
    if fmt != "markdown":
        raise ValueError(f"Unsupported report format '{fmt}': only 'markdown' is generated here.")
    now = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    tp = sim.taste_profile
    sp = sim.safety_profile
    mp = sim.maillard_profile
    vp = sim.volatile_profile

    md = f"""# SAVOUR Simulation Report
*Generated: {now}*
*All scores are predicted relative values. Requires experimental validation.*

---

## Executive Summary
**Source:** {sim.source_name}
**Condition:** {sim.condition_summary}
**Safety Grade:** {sp.safety_grade.value} | **Overall Safety Risk:** {sp.overall_safety_risk:.2f}
{("⚠️ **BLOCKED — " + "; ".join(sp.block_reasons or ["high safety risk"]) + ". Not recommended for production.**") if sp.blocked else f"Not blocked by the screening gate (grade {sp.safety_grade.value}). This is a screening estimate, not a safety clearance."}

{sim.agent_summary or ""}

---

## Predicted Taste Profile
| Attribute | Score |
|-----------|-------|
| Kokumi | {tp.kokumi:.3f} |
| Umami | {tp.umami:.3f} |
| Bitterness | {tp.bitter:.3f} |
| Mouthfulness | {tp.mouthfulness:.3f} |
| Continuity | {tp.continuity:.3f} |
| Brothy | {tp.brothy:.3f} |
| Roasted | {tp.roasted:.3f} |
| Beany | {tp.beany:.3f} |
| Burnt | {tp.burnt:.3f} |

*Predicted relative scores (0-1). Requires sensory panel or e-tongue validation.*

---

## Top Kokumi Peptides
{chr(10).join(f"- `{p}`" for p in sim.top_kokumi_peptides[:10])}

## Top Umami Peptides
{chr(10).join(f"- `{p}`" for p in sim.top_umami_peptides[:10])}

## Top Bitter Peptides (Risk)
{chr(10).join(f"- `{p}`" for p in sim.top_bitter_peptides[:10])}

---

## Maillard / Chemistry Profile
| Parameter | Score |
|-----------|-------|
| Maillard Desirability | {mp.maillard_desirability:.3f} |
| Browning | {mp.browning_score:.3f} |
| Pyrazine Potential | {mp.pyrazine_potential:.3f} |
| Acrylamide Risk | {mp.acrylamide_risk:.3f} |
| CML/AGE Risk | {mp.cml_age_risk:.3f} |
| Lysine Retention | {mp.lysine_retention:.3f} |

## Volatile Fingerprint
| Volatile | Score |
|----------|-------|
| Brothy | {vp.brothy:.3f} |
| Meaty | {vp.meaty:.3f} |
| Roasted | {vp.roasted:.3f} |
| Beany | {vp.beany:.3f} |
| Sulfur | {vp.sulfur:.3f} |
| Burnt | {vp.burnt:.3f} |

---

## Safety Gate
**Grade: {sp.safety_grade.value}**

{"**Safety Flags:**" + chr(10) + chr(10).join(f"- {f}" for f in sp.safety_flags) if sp.safety_flags else "No significant safety flags."}

---

## Recommended Process
{sim.agent_recommendation or "See condition summary above."}

## Concerns
{chr(10).join(f"- {c}" for c in (sim.agent_concerns or [])) or "None identified."}

---
"""

    if opt:
        md += "## Optimisation Results\n"
        for r in opt.best_conditions[:5]:
            md += f"- **Rank {r.rank}** (score {r.objective_score:.3f}): {r.explanation}\n"
        md += "\n"

    if doe:
        md += f"## DOE Plan ({doe.n_runs} runs)\n"
        md += f"Design: {doe.design_type}\n\n"
        md += "| Run | Type | Enzymes | pH | Temp | Time | Predicted Score |\n"
        md += "|-----|------|---------|-----|------|------|----------------|\n"
        for run in doe.runs[:16]:
            enzymes = "+".join(e.value for e in run.condition.enzyme_sequence) or "none"
            md += f"| {run.run_id} | {run.run_type} | {enzymes} | {run.condition.pH} | {run.condition.temperature_c} | {run.condition.hydrolysis_time_h}h | {('%.3f' % run.predicted_score) if run.predicted_score is not None else 'n/a'} |\n"
        md += f"\n*{doe.notes}*\n\n"

    md += """---

## Limitations
- All scores are heuristic predictions. Sensory perception is matrix-dependent.
- Peptide abundance requires LC-MS/MS validation.
- Toxicity/allergenicity flags are screening estimates only.
- Regulatory compliance requires validated analytical methods.
- Kinetic models use relative Arrhenius-like factors, not absolute rate constants.

*SAVOUR v0.1.0 — Phylo*
"""

    filename = f"savoury_twin_report_{datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%d_%H%M%S')}.md"
    return ReportResult(content=md, format=fmt, filename=filename)
