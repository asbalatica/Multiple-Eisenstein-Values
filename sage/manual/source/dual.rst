Dual Brunault–Zudilin relations
================================

.. module:: mev.dual
   :synopsis: Invariant contractions at the elliptic endpoints.

.. currentmodule:: mev

These functions form relations from the two elliptic endpoints for
a **list of modular weights**. They assemble the endpoint equations in
signed Mellin coordinates :math:`P(u)=i^{\sum s_i}\Lambda(u)` and
separate the real and imaginary parts. Each part is an expression in
the real MEV parent and is to be equated to zero. For reflection of
a single specified word see :meth:`MultiEisensteins.Element.dual`.
For endpoint and collision terms of horizontal moments, see :doc:`moments`.

Invariant contractions
----------------------

.. function:: invariants(weights)

   Return the tuple of noncrossing bracket monomials of multidegree
   :math:`(k_1-2,\ldots,k_r-2)`. Use at least two even weights, each
   at least four. A graph is a tuple of triples ``(i, j, a)`` denoting
   :math:`\Omega_{ij}^{a}`. Slot indices start at zero.

   .. sage::

      from mev import invariants
      invariants((4, 4, 6))
      invariants((4, 6))
      len(invariants((4, 4, 4, 4)))

   For :math:`(4,4,6)` the sole contraction is
   :math:`\Omega_{02}^2\Omega_{12}^2`. The sums of the incident powers
   are :math:`2,2,4`, as required.

Endpoint equations
------------------

.. function:: dual_endpoint(weights, invariant=0, *, periods=None)

   Return the pair ``(real, imaginary)`` for the invariant of the
   specified zero-based index. The default substitutes exact single
   values, retaining longer words. With no invariant this call raises
   ``ValueError``.

   .. sage::

      from mev import dual_endpoint
      re, im = dual_endpoint((4, 6, 8))
      re.is_formally_zero(), im.is_formally_zero()
      re.simplify(), im.simplify()

.. function:: dual_endpoint_relations(weights, *, periods=None, graphs=None)

   Return a tuple of pairs, one per graph, in the order of
   :func:`invariants` unless ``graphs`` is supplied. With no admissible
   graph the result is ``()``. A supplied graph must have the indicated
   degree at every slot.

   The optional ``periods`` argument is a dictionary keyed by proper
   Mellin subwords or a callable on such words. It replaces the values
   **before** multiplication. For longer inputs this can avoid expanding
   a large shuffle of unreduced words. Include the single-letter
   substitutions in the map as well.

   .. sage::

      from mev import MEV, invariants, dual_endpoint_relations
      ks = (4, 4, 6)
      graphs = invariants(ks)
      sub = lambda u: MEV(u).simplify()
      dual_endpoint_relations(ks, periods=sub, graphs=graphs)
      dual_endpoint_relations((4, 6))

   These relations concern the selected contractions. Vanishing of
   the two returned parts checks those equations alone.
