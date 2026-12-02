"""
SAVOUR — Source Profiler
Enriches FoodSource with composition priors from food matrix database.

Fields filled from DB when still at default values:
  protein_pct, fat_pct, asparagine_mg_g, glutamate_mg_g, lysine_mg_g,
  lox_risk, nucleotide_level

composition_source is set to:
  "database_prior" — all filled fields came from DB (user provided no overrides)
  "user_provided"  — no fields were filled from DB (user set everything)
  "mixed"          — some fields from DB, some from user
"""
from __future__ import annotations
import json
from pathlib import Path
from typing import Dict, Optional
from core.schemas import FoodSource, Composition


_FOOD_DB: Optional[Dict] = None

# Default values for each Composition field — used to detect "user has not changed this"
_COMPOSITION_DEFAULTS = {
    "protein_pct": 70.0,
    "fat_pct": 5.0,
    "asparagine_mg_g": 5.0,
    "glutamate_mg_g": 80.0,
    "lysine_mg_g": 30.0,
    "lox_risk": None,
    "nucleotide_level": 0.0,
}


def load_food_db(data_dir: Path = None) -> Dict:
    global _FOOD_DB
    if _FOOD_DB is not None:
        return _FOOD_DB
    if data_dir is None:
        data_dir = Path(__file__).parent.parent.parent / "data" / "seed"
    with open(data_dir / "food_sources.json") as f:
        raw = json.load(f)
    _FOOD_DB = {s["id"]: s for s in raw["sources"]}
    return _FOOD_DB


def profile_source(source: FoodSource) -> FoodSource:
    """
    Enrich source with database priors where composition fields are still at defaults.

    Sets composition_source to:
    - "database_prior" if all enriched fields came from DB
    - "user_provided"  if no fields were filled from DB
    - "mixed"          if some fields from DB, some from user
    """
    db = load_food_db()
    prior = db.get(source.source_type.value, db.get("custom", {}))
    comp = source.composition
    if comp.composition_source in ("database_prior", "mixed"):
        return source  # already profiled: re-profiling would mistake DB-filled values for user input
    # A field the caller explicitly set (even to a value equal to the default) is user
    # data and must never be replaced by a database prior. pydantic records this.
    explicit = set(getattr(comp, "model_fields_set", set()))

    filled_from_db = []
    user_provided = []

    # protein_pct
    if "protein_pct" not in explicit and comp.protein_pct == _COMPOSITION_DEFAULTS["protein_pct"] and "protein_pct" in prior:
        comp.protein_pct = prior["protein_pct"]
        filled_from_db.append("protein_pct")
    else:
        user_provided.append("protein_pct")

    # fat_pct
    if "fat_pct" not in explicit and comp.fat_pct == _COMPOSITION_DEFAULTS["fat_pct"] and "fat_pct" in prior:
        comp.fat_pct = prior["fat_pct"]
        filled_from_db.append("fat_pct")
    else:
        user_provided.append("fat_pct")

    # asparagine_mg_g
    if "asparagine_mg_g" not in explicit and comp.asparagine_mg_g == _COMPOSITION_DEFAULTS["asparagine_mg_g"] and "asparagine_mg_g" in prior:
        comp.asparagine_mg_g = prior["asparagine_mg_g"]
        filled_from_db.append("asparagine_mg_g")
    else:
        user_provided.append("asparagine_mg_g")

    # glutamate_mg_g
    if "glutamate_mg_g" not in explicit and comp.glutamate_mg_g == _COMPOSITION_DEFAULTS["glutamate_mg_g"] and "glutamate_mg_g" in prior:
        comp.glutamate_mg_g = prior["glutamate_mg_g"]
        filled_from_db.append("glutamate_mg_g")
    else:
        user_provided.append("glutamate_mg_g")

    # lysine_mg_g
    if "lysine_mg_g" not in explicit and comp.lysine_mg_g == _COMPOSITION_DEFAULTS["lysine_mg_g"] and "lysine_mg_g" in prior:
        comp.lysine_mg_g = prior["lysine_mg_g"]
        filled_from_db.append("lysine_mg_g")
    else:
        user_provided.append("lysine_mg_g")

    # lox_risk (None = not set by user)
    if comp.lox_risk is None and "lox_risk" in prior:
        comp.lox_risk = prior["lox_risk"]
        filled_from_db.append("lox_risk")
    elif comp.lox_risk is not None:
        user_provided.append("lox_risk")

    # nucleotide_level
    if "nucleotide_level" not in explicit and comp.nucleotide_level == _COMPOSITION_DEFAULTS["nucleotide_level"] and "nucleotide_level" in prior:
        comp.nucleotide_level = prior["nucleotide_level"]
        filled_from_db.append("nucleotide_level")
    else:
        user_provided.append("nucleotide_level")

    # Set composition_source
    if filled_from_db and not user_provided:
        comp.composition_source = "database_prior"
    elif filled_from_db and user_provided:
        comp.composition_source = "mixed"
    else:
        comp.composition_source = "user_provided"

    source.composition = comp
    return source
