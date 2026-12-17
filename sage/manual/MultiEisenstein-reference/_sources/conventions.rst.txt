Getting started and conventions
===============================

.. currentmodule:: mev

Starting Sage
-------------

Start ``sage`` in the directory containing ``mev/__init__.py`` and
``examples.sage``. In a Sage notebook, put that directory on
``sys.path`` before importing ``mev`` if the notebook is elsewhere.
For a Python script, activate the environment containing SageMath and
run ``python script.py`` with the package on the Python path. Keep the
compressed files in ``mev/data`` in place.

.. sage::

   import mev
   mev.__version__
   from mev import MultiEisenstein, MultiEisensteins
   a = MultiEisenstein(4, 1)
   a
   a.parent() is MultiEisensteins(QQ)
   a * a

The multiplicity two counts the two shuffles of the one-letter word
with itself. The empty word gives the unit. The names :func:`MEV` and
:class:`MEVs` abbreviate the constructor and its parent.

.. list-table::
   :header-rows: 1
   :widths: 29 39 32

   * - Purpose
     - Full name
     - Short form
   * - Construct a word
     - :func:`MultiEisenstein`
     - ``MEV(4, 1)``
   * - Get the symbolic parent
     - :class:`MultiEisensteins`
     - ``MEVs()``
   * - Evaluate numerically
     - :class:`MultiEisensteinValues`
     - ``Values((4, 1))``

The longer spelling :class:`MultipleEisensteinValues` is an alias for
the symbolic parent. Use :data:`Values` for the shared numerical evaluator.

The real integral
-----------------

For even :math:`k\geq 4` put

.. math::

   \mathbb G_k(\tau)=-\frac{B_k}{2k}
       +\sum_{n\geq 1}\sigma_{k-1}(n)e^{2\pi i n\tau}.

A letter :math:`(k,s)` has :math:`1\leq s<k`. For an ordered word
:math:`u=((k_1,s_1),\ldots,(k_r,s_r))` the convention is

.. math::

   \Lambda(u)=\int_{0<t_1<\cdots<t_r<\infty}^{*}
       \prod_{i=1}^r\mathbb G_{k_i}(it_i)\,t_i^{s_i-1}\,dt_i,
   \qquad \Lambda(\varnothing)=1.

The star denotes tangential regularization at the two cusps. The first
letter belongs to the smallest integration variable. The weight is
:math:`w=\sum_i k_i` and the length is :math:`r`. Passing to the
:math:`\tau`-coordinate convention multiplies this real number by
:math:`i^{\sum_i s_i}`. The option ``holomorphic=True`` in
:func:`multiple_eisenstein_value` applies this factor.

The display ``Lambda(4,6;1,2)`` separates weights from exponents.
In a flat call, replace the semicolon by a comma. In moment notation
each power of :math:`t` is :math:`j=s-1`.

.. sage::

   from mev import MEV
   x = MEV((4, 1), (6, 2))
   x == MEV(4, 6, 1, 2) == MEV.from_lists([4, 6], [1, 2])
   x.weight(), x.length()
   x.iterated()
   x.iterated().composition() == x

Three ways to compare values
----------------------------

Reflection at :math:`t=1` identifies the two endpoints of the weight-four
single. In the formal basis they have different indices. This example
checks the formal expressions, then the exact comparison, then the
numerical integrals.

.. sage::

   from mev import MEV
   x, y = MEV(4, 1), MEV(4, 3)
   x.is_identical(y)
   x == y
   x.is_equal(y)
   (x - y).simplify()
   abs(x.n(prec=100) - y.n(prec=100)) < 2**(-90)

Use ``is_identical`` to check coefficients before reduction. Equality
``==`` first compares the formal sums, then uses the period comparison
of :meth:`~MultiEisensteins.Element.is_equal` when they differ.
An unavailable comparison can raise :exc:`ComparisonRequired`. A small
numerical residual alone cannot establish an identity.

A reduction with a lower term
-----------------------------

Take :math:`a=\Lambda(4;1)` and consider :math:`a^2+a` in bidegree
:math:`(8,2)`. The term :math:`a` already belongs to a smaller space.
The quotient :func:`Q` removes it. A reduction trace keeps it separately.

.. sage::

   from mev import MEV, Q
   a = MEV(4, 1)
   V = Q(8, 2)
   V.basis()
   t = V.reduction(a * a + a)
   t.coordinates
   t.result
   t.lower
   t.verify()

The identity checked here is ``t.source = t.result + t.lower`` in the
chosen comparison. The :doc:`spaces` page explains the two cutoffs.
For an arbitrary list of expressions, start with :func:`span`.
