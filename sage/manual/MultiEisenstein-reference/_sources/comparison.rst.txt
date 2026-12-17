Supplying a comparison matrix
==============================

.. module:: mev.comparison
   :synopsis: Rational tests on a common list of periods.

.. currentmodule:: mev

A joint comparison puts several families of expressions into one
rational vector space. Each input expression labels a **column** of
the matrix :math:`J`. Its rows are tests. In contrast,
:meth:`Space.matrix` puts the resulting coordinates in rows.

A complete small example
------------------------

In weight at most four and length at most one, take the ordered
coordinates :math:`1,\Lambda(4;1)`. The even single equals
:math:`-1/288` and the reflected endpoint equals :math:`\Lambda(4;1)`.
These two identities specify the last two columns.

.. sage::

   from mev import Comparison, MEV
   a, b, c = MEV(4, 1), MEV(4, 2), MEV(4, 3)
   labels = [MEV(), a, b, c]
   J = matrix(QQ, [[1, 0, -QQ(1)/288, 0], [0, 1, 0, 1]])
   C = Comparison(labels, J, degrees=[0, 1])
   C(a - c)
   V = C.space("calM", 4, 1)
   V.basis()
   V.graded_dimensions()
   V.matrix(labels)

A comparison is local to the spaces and spans built from it. It does
not install new identities globally. The user supplies the arithmetic
meaning and completeness of the tests. Rank and consistency checks
alone cannot establish that meaning.

Constructors
------------

.. class:: Comparison(labels, J, degrees=None, *, candidates=None, description="supplied joint comparison")

   INPUT:

   - ``labels`` -- an ordered iterable of expressions, including the
     unit when needed. A supplied linear combination is a single label.
   - ``J`` -- an exact rational matrix with one column per label.
     Inexact Sage matrices are rejected. Formally dependent labels
     must have compatible columns.
   - ``degrees`` -- optional nonnegative coradical test order per row.
     The dimension of a span only needs the columns. Computation of
     graded space dimensions also requires the orders.
   - ``candidates`` -- optional dictionary of spanning lists for the
     explicit algebras, keyed by ``'S'``, ``'Z'`` or ``'D'``. Include
     their columns in the joint comparison.
   - ``description`` -- text identifying the method in reduction traces.

   The attributes ``labels``, ``matrix``, ``degrees``, ``candidates``
   and ``description`` retain these data. The matrix is immutable.

   .. method:: __call__(x)
               degree(i)

      ``C(x)`` returns the sparse dictionary of nonzero test values,
      keyed by zero-based row number. It extends linearly to the
      formal span of the labels. A missing column raises
      :exc:`ComparisonRequired`. ``degree(i)`` gives the specified
      order, defaulting to zero if no orders were provided.

   .. classmethod:: from_periods(labels, **kw)

      Use the built-in exact comparison on the supplied periods.
      The resulting rows carry coradical degrees. All labels must
      already have compatible comparison coordinates.

   .. classmethod:: from_relations(labels, relations, **kw)

      Each row of ``relations`` represents a relation on the list of
      labels. Its right kernel gives the comparison rows. A complete
      set of relations determines the ungraded dimension. An incomplete
      list gives an upper bound. Supply ordered tests to determine the
      coradical filtration.

      .. sage::

         from mev import MEV, Comparison
         labels = [MEV(), MEV(4, 1), MEV(4, 2), MEV(4, 3)]
         C = Comparison.from_periods(labels)
         R = C.matrix.right_kernel_matrix()
         B = Comparison.from_relations(labels, R)
         B.space("calM", 4, 1).length_polynomial()

   .. classmethod:: from_tests(labels, tests, **kw)

      Let ``tests[j]`` span all tests of order at least ``j``. Each
      matrix has one column per label. The row spaces must form a
      descending chain. The constructor selects independent rows
      starting with the highest order and records the orders.

      .. sage::

         from mev import Comparison, MEV
         labels = [MEV(), MEV(4, 1), MEV(4, 3)]
         A = matrix(QQ, [[1, 0, 0], [0, 1, 1]])
         B = matrix(QQ, [[0, 1, 1]])
         C = Comparison.from_tests(labels, [A, B])
         C.degrees
         C.span(labels).graded_dimensions()

   .. classmethod:: with_expansions(labels, J, degrees, explicit, V, **kw)

      Adjoin explicit expressions to the existing labels. The matrix
      ``V`` has one row per old label and one column per new expression.
      Each column expresses the new period in the old list. The joint
      matrix is :math:`[J\mid JV]`. The added expressions supply the
      candidate list for ``Z``.

      .. sage::

         from mev import Comparison, MEV, xi
         x, z = MEV(4, 1), xi(3)
         J = matrix(QQ, [[1]])
         V = matrix(QQ, [[-1]])
         C = Comparison.with_expansions([x], J, [1], [z], V)
         C.matrix
         C(x + z)
         C.intersection([x], [z])
         C.intersection([x], [z], side="left")

   .. classmethod:: from_operators(labels, conjugation, frobenius, unit=0, **kw)

      Compute the descending tests of the two-operator construction
      in Section 16 of the companion manuscript. Supply two exact
      square matrices acting on the left, of size ``len(labels)``.
      Conjugation must be an involution and Frobenius invertible.
      Both fix the row indexed by ``unit``. Frobenius must have a
      unique fixed vector normalized to one at that position.

      The calculation closes the fixed vector's span under the operators
      and uses powers of the radical of the generated algebra. The
      attribute ``operator_statistics`` records the stabilization step,
      algebra dimension and radical dimension. The following small
      matrices illustrate the linear algebra only. The constructor
      needs the operators as input for any arithmetic application.

      .. sage::

         from mev import Comparison, MEV
         c = matrix(QQ, [[1, 0], [1, -1]])
         f = diagonal_matrix(QQ, [1, 2])
         C = Comparison.from_operators([MEV(), MEV(4, 1)], c, f)
         C.operator_statistics

   .. method:: span(xs, denominator=())

      Return a :class:`~mev.linear.LinearSpan` of the columns of
      ``xs`` modulo the span of the denominator columns. The denominator
      is eliminated first.

   .. method:: intersection(left, right, *, side="right")

      Return a tuple of lifts of an intersection basis. The default
      expresses the answer in terms of the right list. Set
      ``side="left"`` for the other choice of representatives.

   .. method:: subspace(name, w, r)
               space(name, w, r)

      ``subspace`` returns generators for a family before quotienting.
      For ``M`` use exact words and for ``calM`` the whole rectangle.
      ``P`` uses its product list. ``S`` has a built-in list and ``Z``
      can use the unrestricted explicit candidates. For ``D`` provide
      candidates. Explicit candidates are intersected with the
      rectangle in the common comparison.

      ``space`` builds the :class:`Space` with this comparison and
      accepts the quotient names as well. The supplied columns must
      cover all requested generators, including smaller cutoff spaces
      and any products required for the denominator.
