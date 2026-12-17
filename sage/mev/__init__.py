"""Multiple Eisenstein values at level one, for SageMath."""
# Sage initializes its categories in sage.all before the modular submodules.
import sage.all as _sage
from sage.modular.multiple_zeta import (Multizeta, Multizetas, Multizetas_iterated,
                                       MultizetaValues, F_algebra)
from .algebra import (MultiEisenstein, MultiEisensteins, MultipleEisensteinValues,
                      MultipleEisensteinValue, MEVs,
                      MEV, Lambda, xi, L, fword, words, NotInSpace,
                      ComparisonRequired)
from .numeric import evaluate, modular_l_value, clear_numerical_cache
from .boisan import boisan_value
from .numeric import (multiple_eisenstein_value, multiple_eisenstein_values,
                      multiple_zeta_batch, MEVResult)
from .bases import (triple_constraints, corner_constraints, corner_rank,
                    depth_matrix, top_basis, lyndon_basis)
from .comparison import Comparison
from .dimensions import (hilbert_polynomial, hilbert_polynomials, hilbert_series,
                         top_polynomial, hilbert_polynomial_bounds,
                         coradical_polynomial, cusp_count,
                         cumulative_cusps, triple_ranks, algebra_generators)
hilbert_poly = hilbert_polynomial
from .hilbert import (weight_series, hilbert_quasipolynomial, HilbertQuasipolynomial,
                      hilbert_bound_series, hilbert_quasipolynomial_bounds, analytic_upper)
from .spaces import (Space, M, calM, Mfil, Q, Qind, S, Z, P, D, QS, QZ, QP,
                    QD, span, dimension, basis, reduce_to_basis, reduce_Z)
from .zetas import (reduce_multizetas, SAGE_MAX_WEIGHT, MultizetaFactors, multizeta_polynomial,
                    from_multizeta_polynomial)
from .linear import Reduction, correct_word
from .generated import A, GeneratedAlgebra
from .recognition import guess_reduction, NumericalReduction
from .subspaces import walk_bound, walk_profile
from .moments import (dual_faces, dual_collision, collision_polynomials,
                      pair_primitive, moment)
from .reduction import (reduce_double, TABLE_LIMIT, DOUBLE_COMPARISON_LIMIT,
                        DOUBLE_TABLE_LIMIT)
from .word_basis import edge_basis, edge_words, delta_words
from .dual import dual_endpoint, dual_endpoint_relations, invariants
from .operations import (MultiEisensteinValues, Values, phi_on_basis,
                         phi_on_multiplicative_basis, odd_derivative, rho_inverse,
                         single_valued_coefficients, coeff_phi, D_on_compo,
                         rho_matrix_inverse)
from .iterated import (MultipleEisensteinValues_iterated, MEVs_iterated, MEV_iterated,
                       composition_to_iterated, iterated_to_composition, dual_word,
                       dual_composition, minimize_term)

MultiEisenstein_iterated = MEV_iterated
MultiEisensteins_iterated = MEVs_iterated
MultiZeta = Multizeta
MultiZetas = Multizetas
MultiZetas_iterated = Multizetas_iterated
from_multizeta = MEVs().from_multizeta
from_f_alphabet = MEVs().from_f_alphabet

__version__ = "0.1.0"

# Keep implementation modules out of a Sage notebook's global namespace.
from types import ModuleType as _ModuleType
__all__ = tuple(k for k,v in globals().items()
                if not k.startswith("_") and not isinstance(v,_ModuleType))
