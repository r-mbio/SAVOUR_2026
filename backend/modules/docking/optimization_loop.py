"""
SAVOUR — Docking-Guided Optimization Loop

Iterative optimization that uses docking scores to refine hydrolysis parameters.
If docking finds significant bitterness, it goes back to optimize parameters to reduce it.
"""
from __future__ import annotations
import numpy as np
from typing import Dict, List, Tuple, Optional
from dataclasses import dataclass, field
from modules.docking.taste_receptor_docking import TasteReceptorDocking, DockingResult
from modules.hydrolysis.sequential_hydrolysis import run_sequential_hydrolysis
from modules.taste.multitaste_model import EnsembleTastePredictor


@dataclass
class OptimizationState:
    """State of the optimization loop."""
    iteration: int
    peptides: List[str]
    docking_scores: Dict[str, Dict[str, float]]  # peptide -> {receptor: score}
    taste_scores: Dict[str, Dict[str, float]]  # peptide -> {taste: score}
    parameters: Dict  # Current hydrolysis parameters
    objective_value: float
    converged: bool = False
    reason: str = ""


@dataclass
class OptimizationResult:
    """Final result from optimization loop."""
    best_parameters: Dict
    best_peptides: List[str]
    best_scores: Dict[str, Dict[str, float]]
    iterations: int
    convergence_reason: str
    history: List[OptimizationState] = field(default_factory=list)


class DockingGuidedOptimizer:
    """
    Iterative optimizer that uses docking scores to refine hydrolysis parameters.
    
    Workflow:
    1. Run hydrolysis with current parameters
    2. Dock all peptides to taste receptors
    3. Evaluate taste scores
    4. Check if objectives are met
    5. If not, adjust parameters and repeat
    """
    
    def __init__(self, 
                 target_profile: Dict[str, float],
                 max_iterations: int = 10,
                 convergence_threshold: float = 0.1):
        """
        Initialize optimizer.
        
        Args:
            target_profile: Target taste scores {'kokumi': 0.8, 'umami': 0.7, 'bitter': 0.1}
            max_iterations: Maximum optimization iterations
            convergence_threshold: Threshold for convergence
        """
        self.target_profile = target_profile
        self.max_iterations = max_iterations
        self.convergence_threshold = convergence_threshold
        
        # Initialize engines
        self.docking_engine = TasteReceptorDocking()
        # Hydrolysis is a function, not a class
        
        # Try to load taste predictor (may not be available)
        try:
            self.taste_predictor = EnsembleTastePredictor()
        except Exception:
            self.taste_predictor = None
    
    def optimize(self, 
                 protein_sequence: str,
                 initial_parameters: Optional[Dict] = None) -> OptimizationResult:
        """
        Run optimization loop.
        
        Args:
            protein_sequence: Protein sequence to hydrolyze
            initial_parameters: Initial hydrolysis parameters
            
        Returns:
            OptimizationResult with best parameters and peptides
        """
        if initial_parameters is None:
            initial_parameters = self._default_parameters()
        
        history = []
        best_state = None
        best_objective = float('inf')
        
        for iteration in range(self.max_iterations):
            print(f"\n{'='*60}")
            print(f"Iteration {iteration + 1}/{self.max_iterations}")
            print(f"{'='*60}")
            
            # Run hydrolysis
            peptides = self._run_hydrolysis(protein_sequence, initial_parameters)
            print(f"Generated {len(peptides)} peptides")
            
            if not peptides:
                # No peptides means nothing to score: never report this as convergence
                # (mean over an empty pool is NaN, and NaN comparisons are all False).
                print("  ⚠ No peptides generated with current parameters")
                state = OptimizationState(
                    iteration=iteration, peptides=[], docking_scores={}, taste_scores={},
                    parameters=initial_parameters.copy(), objective_value=float('inf'),
                    converged=False, reason="No peptides generated",
                )
                history.append(state)
                if best_state is None:
                    best_state = state
                initial_parameters = self._recover_empty(initial_parameters)
                continue

            # Dock peptides
            docking_scores = self._dock_peptides(peptides)
            
            # Get taste scores
            taste_scores = self._get_taste_scores(peptides, docking_scores)
            
            # Calculate objective
            objective = self._calculate_objective(taste_scores)
            print(f"Objective value: {objective:.4f}")
            
            # Create state
            state = OptimizationState(
                iteration=iteration,
                peptides=peptides,
                docking_scores=docking_scores,
                taste_scores=taste_scores,
                parameters=initial_parameters.copy(),
                objective_value=objective
            )
            history.append(state)
            
            # Check if this is the best so far
            if objective < best_objective:
                best_objective = objective
                best_state = state
                print(f"✓ New best objective: {objective:.4f}")
            
            # Check convergence
            if self._check_convergence(taste_scores):
                print(f"✓ Converged at iteration {iteration + 1}")
                state.converged = True
                state.reason = "Target profile achieved"
                
                return OptimizationResult(
                    best_parameters=best_state.parameters,
                    best_peptides=best_state.peptides,
                    best_scores=best_state.taste_scores,
                    iterations=iteration + 1,
                    convergence_reason="Target profile achieved",
                    history=history
                )
            
            # Adjust parameters
            initial_parameters = self._adjust_parameters(initial_parameters, taste_scores, objective)
            print(f"Adjusted parameters: {initial_parameters}")
        
        # Return best result if not converged
        print(f"\nReached maximum iterations ({self.max_iterations})")
        if best_state is None or not best_state.peptides:
            return OptimizationResult(
                best_parameters=best_state.parameters if best_state else initial_parameters,
                best_peptides=[], best_scores={}, iterations=self.max_iterations,
                convergence_reason="No peptides were generated under any tried parameters",
                history=history,
            )
        return OptimizationResult(
            best_parameters=best_state.parameters,
            best_peptides=best_state.peptides,
            best_scores=best_state.taste_scores,
            iterations=self.max_iterations,
            convergence_reason="Maximum iterations reached",
            history=history
        )
    
    def _run_hydrolysis(self, protein_sequence: str, parameters: Dict) -> List[str]:
        """Run the stepwise hydrolysis model with the full parameter set.

        parameters: 'enzymes' (list) or legacy 'enzyme' (str), 'temperature', 'ph',
        'time_hours'. Temperature, pH and time reach the kinetic/abundance model, so
        adjusting them in _adjust_parameters actually changes the outcome.
        """
        enzymes = parameters.get('enzymes') or [parameters.get('enzyme', 'trypsin')]
        enzyme_ids = [e.lower() for e in enzymes]
        result = run_sequential_hydrolysis(
            [protein_sequence], enzyme_ids,
            pH=parameters.get('ph', 7.0),
            temperature_c=parameters.get('temperature', 45),
            time_h=parameters.get('time_hours', 6),
            missed_cleavages=1, min_len=2, max_len=20,
        )
        return [p.sequence for p in result.peptides]

    MAX_DOCKED = 8   # GNINA costs ~14 s per peptide-receptor pair; dock a representative panel only

    def _dock_peptides(self, peptides: List[str]) -> Dict[str, Dict[str, float]]:
        """Dock a panel of the most promising peptides (by the platform's taste scorer) to all receptors."""
        docking_scores = {}
        from modules.taste.multitaste_model import score_peptide

        def _prior(seq: str) -> float:
            try:
                t = score_peptide(seq)
                return t.kokumi_score + t.umami_score - t.bitter_score
            except Exception:
                return 0.0

        # GNINA time grows steeply with ligand size (minutes for 15-20-mers), so dock short peptides only
        short = [p for p in peptides if len(p) <= 8] or list(peptides)
        panel = sorted(short, key=_prior, reverse=True)[: self.MAX_DOCKED]
        for peptide in panel:
            try:
                # Dock to all receptors
                results = self.docking_engine.dock_all_receptors(peptide)
                
                # Extract scores
                scores = {
                    'kokumi': results['casr'].final_score,
                    'umami': results['t1r1_t1r3'].final_score,
                    'bitter': results['t2r'].final_score
                }
                docking_scores[peptide] = scores
            except Exception as e:
                print(f"Error docking {peptide}: {e}")
                docking_scores[peptide] = {'kokumi': 0.0, 'umami': 0.0, 'bitter': 0.0}
        
        return docking_scores
    
    def _get_taste_scores(self, peptides: List[str], docking_scores: Dict) -> Dict[str, Dict[str, float]]:
        """Taste scores per peptide from the platform's hybrid scorer (the same stack as run_simulation);
        docking scores are only a fallback if scoring a peptide fails."""
        from modules.taste.multitaste_model import score_peptide

        taste_scores = {}
        for peptide in peptides:
            scores = None
            try:
                t = score_peptide(peptide)
                scores = {'kokumi': t.kokumi_score, 'umami': t.umami_score, 'bitter': t.bitter_score}
            except Exception:
                scores = docking_scores.get(peptide)
            taste_scores[peptide] = scores or {'kokumi': 0.0, 'umami': 0.0, 'bitter': 0.0}
        return taste_scores

    def _calculate_objective(self, taste_scores: Dict[str, Dict[str, float]]) -> float:
        """
        Calculate objective function.
        
        Objective: Minimize distance to target profile
        """
        if not taste_scores:
            return float('inf')
        # Average scores across all peptides
        avg_scores = {
            'kokumi': np.mean([s['kokumi'] for s in taste_scores.values()]),
            'umami': np.mean([s['umami'] for s in taste_scores.values()]),
            'bitter': np.mean([s['bitter'] for s in taste_scores.values()])
        }
        
        # Calculate distance to target
        distance = 0
        for taste, target in self.target_profile.items():
            actual = avg_scores.get(taste, 0.0)
            distance += (actual - target) ** 2
        
        return np.sqrt(distance)
    
    def _check_convergence(self, taste_scores: Dict[str, Dict[str, float]]) -> bool:
        """Check if optimization has converged."""
        if not taste_scores:
            return False
        # Average scores
        avg_scores = {
            'kokumi': np.mean([s['kokumi'] for s in taste_scores.values()]),
            'umami': np.mean([s['umami'] for s in taste_scores.values()]),
            'bitter': np.mean([s['bitter'] for s in taste_scores.values()])
        }
        
        # Check if within threshold of target
        for taste, target in self.target_profile.items():
            actual = avg_scores.get(taste, 0.0)
            if abs(actual - target) > self.convergence_threshold:
                return False
        
        return True
    
    def _adjust_parameters(self, parameters: Dict, taste_scores: Dict, objective: float) -> Dict:
        """
        Adjust hydrolysis parameters based on taste scores.
        
        Strategy:
        - If bitter is too high: Switch to debittering enzymes
        - If kokumi is too low: Increase hydrolysis time
        - If umami is too low: Adjust pH for umami release
        """
        # Average scores
        avg_scores = {
            'kokumi': np.mean([s['kokumi'] for s in taste_scores.values()]),
            'umami': np.mean([s['umami'] for s in taste_scores.values()]),
            'bitter': np.mean([s['bitter'] for s in taste_scores.values()])
        }
        
        new_parameters = parameters.copy()
        enzymes = list(new_parameters.get('enzymes') or [new_parameters.get('enzyme', 'trypsin')])

        # Bitterness reduction: ADD an exopeptidase step after the endoprotease. Replacing
        # the endoprotease by an exopeptidase would leave nothing to cleave the protein.
        if avg_scores['bitter'] > self.target_profile['bitter'] + 0.2:
            print("  ⚠ High bitterness detected - adding aminopeptidase N debittering step")
            if 'aminopeptidase_n' not in enzymes:
                enzymes.append('aminopeptidase_n')
            new_parameters['time_hours'] = min(8, new_parameters['time_hours'] + 1)

        # Kokumi enhancement
        if avg_scores['kokumi'] < self.target_profile['kokumi'] - 0.2:
            print("  ⚠ Low kokumi detected - increasing hydrolysis time")
            new_parameters['time_hours'] = min(8, new_parameters['time_hours'] + 1)
            new_parameters['temperature'] = min(60, new_parameters['temperature'] + 5)

        # Umami enhancement
        if avg_scores['umami'] < self.target_profile['umami'] - 0.2:
            print("  ⚠ Low umami detected - adjusting pH")
            new_parameters['ph'] = max(5.0, min(8.0, new_parameters['ph'] + 0.5))

        new_parameters['enzymes'] = enzymes
        return new_parameters

    def _recover_empty(self, parameters: Dict) -> Dict:
        """Parameters produced no peptides (e.g. an exopeptidase-only cascade): make sure
        an endoprotease leads the cascade before retrying."""
        from modules.hydrolysis.protease_rules import get_protease
        enzymes = list(parameters.get('enzymes') or [parameters.get('enzyme', 'trypsin')])
        def _is_endo(e):
            try:
                r = get_protease(e)
                return not r.is_modifier and not r.is_exopeptidase
            except ValueError:
                return False
        if not any(_is_endo(e) for e in enzymes):
            enzymes.insert(0, 'trypsin')
        new_parameters = parameters.copy()
        new_parameters['enzymes'] = enzymes
        return new_parameters

    def _default_parameters(self) -> Dict:
        """Return default hydrolysis parameters."""
        return {
            'enzyme': 'trypsin',  # Use full enzyme ID
            'temperature': 45,
            'ph': 7.0,
            'time_hours': 6
        }


# Convenience function
def optimize_for_taste(protein_sequence: str, 
                      target_profile: Dict[str, float],
                      max_iterations: int = 10) -> OptimizationResult:
    """
    Optimize hydrolysis parameters for target taste profile.
    
    Args:
        protein_sequence: Protein sequence to hydrolyze
        target_profile: Target taste scores {'kokumi': 0.8, 'umami': 0.7, 'bitter': 0.1}
        max_iterations: Maximum optimization iterations
        
    Returns:
        OptimizationResult with best parameters and peptides
    """
    optimizer = DockingGuidedOptimizer(
        target_profile=target_profile,
        max_iterations=max_iterations
    )
    
    return optimizer.optimize(protein_sequence)
