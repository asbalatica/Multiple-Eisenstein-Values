Working with Sage multizetas
=============================

.. currentmodule:: mev

:func:`MultiZeta` is an alias of Sage's :func:`Multizeta`. Its elements
belong to Sage's ``Multizetas(QQ)``. The symbol :func:`xi` denotes the
normalized real period in the MEV algebra. On a homogeneous numerator of
zeta weight :math:`N` the map into that algebra divides by
:math:`(2\pi)^N`. This rule also applies in mixed arithmetic. It works
term by term on sums of different weights.

.. sage::

   from sage.modular.multiple_zeta import Multizeta, Multizetas
   from mev import MultiEisenstein, MultiEisensteins, MultiZeta, L, xi, from_multizeta
   A = MultiEisensteins(QQ)
   MultiZeta is Multizeta
   A.has_coerce_map_from(Multizetas(QQ))
   A(Multizeta(3, 5)) == xi(3, 5)
   MultiEisenstein(4, 1) + Multizeta(3) == 0
   Multizeta(3).iterated() * L(12) == xi(3) * L(12)
   from_multizeta(Multizeta(2)) == QQ(1)/24

A polynomial with native coefficients
--------------------------------------

For an explicit value in :func:`Z` within the native basis table,
``to_multizeta()`` returns a Sage polynomial over ``Multizetas(QQ)``.
Its first variable is
:math:`T=(2\pi)^{-1}`. The variable ``L12_0_1`` represents :func:`L`
at ``(12, 0, 1)`` with the normalization of :doc:`periods`. Only the
modular variables that occur in the answer are needed. Products retain
their multiplicities.

.. sage::

   from mev import MultiEisenstein, MultiZeta, Multizetas, from_multizeta, Z
   x = MultiEisenstein(4, 10, 2, 5)
   p = Z(14, 2).reduce(x, output="sage")
   p
   p.parent().base_ring() is Multizetas(QQ)
   p.parent().variable_names()
   p[3, 0] == -MultiZeta(3) / 71280
   p[0, 1] == QQ(1) / 540
   p == x.to_multizeta()
   from_multizeta(p) == x

For a pure zeta expression the ring is univariate. Use ``p[N]`` to
extract the weight :math:`N` numerator. The coefficients have Sage's
usual ``phi``, ``iterated`` and ``simplify_full`` methods.

.. sage::

   from mev import MultiEisenstein, MultiZeta, from_multizeta, xi
   x = MultiEisenstein(4, 6, 1, 1)
   p = x.reduce_Z(output="sage", basis="brown")
   p
   p[8].phi()
   from_multizeta(p) == x
   a = xi(3).to_multizeta()
   from_multizeta(a*a) == xi(3)**2

``basis="brown"`` uses Sage's Hoffman basis in the letters 2 and 3.
``basis="filtration"`` selects its filtration basis. These changes of
basis apply to each **whole numerator**, including products. The weight
limit is :data:`SAGE_MAX_WEIGHT` in the installed version of Sage. The
weight of a modular factor does not contribute to this limit. The
default MEV reduction can also use products of lower-weight lifts and
the supplied low-depth formulas. For large products, compute in the MEV
parent before exporting the desired coefficients.

.. sage::

   from mev import L, xi, from_multizeta
   x = xi(3) * L(12)**2
   p = x.to_multizeta()
   p
   p[3, 2]
   from_multizeta(p) == x
   x.reduce_Z(output="coefficients", basis="filtration")

When combining outputs with different sets of variables, the
:ref:`coefficient dictionary <coefficient-keys>` uses the same key
convention throughout. It also avoids choosing a common polynomial ring.

.. function:: multizeta_polynomial(coefficients)

   Build the polynomial from a dictionary keyed by ``(labels, N)``.
   Its coefficients are native multizetas.

.. function:: from_multizeta_polynomial(x)

   Convert the polynomial to the MEV parent. Every coefficient of
   :math:`T^N` must have zeta weight :math:`N`, with arbitrary products
   of the modular variables. :func:`from_multizeta` accepts this input
   directly.

   .. sage::

      from mev import L, xi, multizeta_polynomial, from_multizeta_polynomial
      a = xi(3) * L(12) * L(16) + xi(3, 5) * L(12, 2)
      p = multizeta_polynomial(a.multizeta_coefficients())
      p.parent().variable_names()
      from_multizeta_polynomial(p) == a

Large numerators and products
------------------------------

.. class:: MultizetaFactors

   Sage's polynomial arithmetic can ask for a motivic zero test of
   each coefficient. When a numerator exceeds :data:`SAGE_MAX_WEIGHT`,
   ``to_multizeta()`` and ``reduce_Z(output="sage")`` therefore return
   the factored expansion. This avoids the native zero test and
   preserves the exact lift. Use ``to_multizeta(factored=True)`` to
   request this form at any weight or ``factored=False`` to require
   a polynomial.

   The attribute ``terms`` contains tuples ``(c, factors, N, labels)``.
   Each tuple represents the rational number ``c`` times the product
   of the native Sage multizetas in ``factors``, times :math:`T^N` and
   the product of the modular values indicated by ``labels``.
   The function :func:`from_multizeta` accepts this format directly.

   .. sage::

      from mev import xi, L, from_multizeta, Multizetas
      x = xi(3)**6 * L(12)
      a = x.to_multizeta(factored=True)
      c, factors, N, labels = a.terms[0]
      c, len(factors), N, labels
      all(z.parent() is Multizetas(QQ) for z in factors)
      from_multizeta(a) == x

   .. method:: to_mev()
               coefficients()

      Recover the normalized MEV element, or collect all terms by
      ``(labels, N)`` with native multizeta coefficients. For products
      beyond Sage's weight table the latter uses the convergent
      stuffle formula. Operations on the resulting coefficients that
      require Sage's own motivic basis remain subject to its weight
      limit. Keep the factors for an exact round trip at high weight.

Real identities may specialize the Tate period, in particular
:math:`\xi(2)=1/24`. Consequently the round trip preserves the period.
The chosen numerator can change. Apply operations that depend on the
lift, such as Sage's single-valued map, before this specialization.
See the `Sage multizeta reference <https://doc.sagemath.org/html/en/reference/modfrm/sage/modular/multiple_zeta.html>`_
for the native basis and index conventions.
