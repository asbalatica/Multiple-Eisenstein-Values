Multizetas, odd words and modular L-values
===========================================

.. module:: mev.zetas
   :synopsis: Normalized multizetas and changes of basis.

.. currentmodule:: mev

The same Sage parent can hold a multiple Eisenstein value and the
explicit periods in its reduction. For example, an odd sum of exponents
at weight fourteen can introduce the cusp form :math:`\Delta`.

.. sage::

   from mev import MEV
   x = MEV(6, 8, 1, 2)
   x.as_multizeta()
   x.is_equal(x.as_multizeta())

Normalized periods
------------------

.. function:: xi(*args)

   Construct a normalized multiple zeta value in increasing index order,

   .. math::

      \xi(a_1,\ldots,a_b)=
      \frac{1}{(2\pi)^{\sum_i a_i}}
      \sum_{0<n_1<\cdots<n_b}
      \frac{1}{n_1^{a_1}\cdots n_b^{a_b}}.

   The entries are positive integers with last entry at least two.
   A single list or tuple is allowed. The empty index gives one.
   The formal constructor retains even single zeta values until reduction.

   .. sage::

      from mev import xi
      xi(2), xi(2).simplify()
      xi(1, 2).simplify()
      xi(3, 5).weight(), xi(3, 5).length()

.. function:: L(d, j=0, a=1)

   Construct the real modular period

   .. math::

      \mathcal L_{f,j}
       =\frac{\Lambda(f;d+j)}{(2\pi)^{j+1}}
       =\frac{(d+j-1)!}{(2\pi)^{d+2j+1}}L(f,d+j).

   INPUT:

   - ``d`` -- even cusp weight with :math:`\dim S_d>0`.
   - ``j`` -- nonnegative twist index.
   - ``a`` -- one-based index in the triangular rational basis, from 1
     to :math:`\dim S_d`.

   The basis vector is :math:`f=\Delta^a E_4^b E_6^e`, with
   :math:`e\in\{0,1\}` congruent to :math:`d/2` modulo two and
   :math:`4b=d-12a-6e`. Here :math:`E_4,E_6` have constant term one.
   Thus :math:`f` starts with :math:`q^a`. Its assigned cost is
   :math:`(d+2j+2,2)` and its coradical degree is one.

   .. sage::

      from mev import L
      L(12), L(24, 0, 2)
      L(12).weight(), L(12).length(), L(12).filtration()
      L(12).n(digits=15)

   See :func:`modular_l_value` for numerical evaluation with or without
   the normalizing factor.

.. function:: fword(*args)

   Construct an ordered word in odd letters :math:`f_k` with
   :math:`k\geq3`. A single sequence is also allowed. The empty word is
   the unit. The display ``f(3,5)`` represents one ordered word.
   The product of two factors expands by shuffle when ``phi()`` is applied.

   .. sage::

      from mev import fword, xi
      fword(3, 5)
      (fword(3) * fword(5)).phi()
      xi(3, 5).phi()
      xi(3, 5).phi().is_equal(xi(3, 5))

Conversions from Sage
---------------------

.. function:: from_multizeta(x)

   Convert a native element of ``Multizetas(QQ)`` or
   ``Multizetas_iterated(QQ)`` to this parent. Divide each homogeneous
   term of zeta weight :math:`n` by :math:`(2\pi)^n`. Iterated inputs
   first pass through Sage's ``composition()``. The same function reads
   a :doc:`polynomial with native coefficients <native>` and restores
   its modular factors.

   .. sage::

      from mev import Multizeta, from_multizeta
      z = Multizeta(3, 5)
      from_multizeta(z)
      from_multizeta(z.iterated())
      from_multizeta(z + Multizeta(2))

.. function:: from_f_alphabet(x)

   Convert a native element of ``F_algebra(QQ)`` by specializing each
   :math:`f_2` to :math:`1/24` and keeping the ordered odd letters.

   .. sage::

      from mev import Multizeta, from_f_alphabet
      from_f_alphabet(Multizeta(2).phi())
      from_f_alphabet(Multizeta(3, 5).phi())

.. function:: reduce_multizetas(expr)

   Reduce the zeta and odd-word factors of an MEV expression. Eisenstein
   and modular factors are carried along. The usual reduction processes
   the factors separately, so products can exceed the weight limit
   of the individual factors. Use ``expr.simplify()`` to reduce the
   Eisenstein factors as well.

   .. sage::

      from mev import xi, L, reduce_multizetas
      reduce_multizetas(xi(2) * xi(1, 2) * L(12))

.. data:: SAGE_MAX_WEIGHT

   Maximum **zeta weight** in the installed Sage basis data.
   The package also has selected precomputed cuts and rational
   constructions for two- and three-letter words beyond this range.
   An unsupported change of basis can
   raise :exc:`ComparisonRequired`. For example, one can retain a formal
   word without computing its inverse image.

   .. sage::

      from mev import SAGE_MAX_WEIGHT, fword
      SAGE_MAX_WEIGHT
      fword(3, 5, 7, 9)

.. _coefficient-keys:

Reading multizeta coefficients
------------------------------

The dictionary returned by
:meth:`~MultiEisensteins.Element.multizeta_coefficients` has keys
``(labels, n)``. Each label is a triple ``(d, j, a)``. If the corresponding
value is :math:`c`, its contribution is

.. math::

   \frac{c}{(2\pi)^n}\prod_{(d,j,a)\in\mathrm{labels}}
            \mathcal L_{f_{d,a},j}.

The numerator :math:`c` is a native Sage multizeta. Repeated labels are
retained. Weight zero records a rational coefficient. Supply
``basis="brown"`` or ``basis="hoffman"`` for the Hoffman basis,
``basis="filtration"`` for Sage's filtration basis, or a callable giving
a basis at each weight.

.. sage::

   from mev import L, xi
   (xi(3) * L(12)).multizeta_coefficients()
   z = xi(3, 5)
   z.multizeta_coefficients()
   z.multizeta_coefficients(basis="filtration")

Native Sage objects
-------------------

The following names are re-exported for use alongside ``mev``. See
Sage's `Algebra of motivic multiple zeta values <https://doc.sagemath.org/html/en/reference/modfrm/sage/modular/multiple_zeta.html>`_
for the native operations and sign conventions.

.. function:: Multizeta(*args)
              MultiZeta(*args)

   Construct a native Sage multizeta. Use :func:`from_multizeta` to
   include the real scaling used for MEVs.

.. class:: Multizetas(R)
           MultiZetas(R)

   Sage's composition-indexed multizeta parent over ``R``.

.. class:: Multizetas_iterated(R)
           MultiZetas_iterated(R)

   Sage's binary iterated-integral parent for multizetas.

.. class:: F_algebra(R, start=3)

   Sage's native :math:`f`-alphabet parent, with a separate Tate power.

.. class:: MultizetaValues()

   Sage's numerical cache for ordinary multizetas. For the MEV numerical
   evaluator see :class:`MultiEisensteinValues`.
