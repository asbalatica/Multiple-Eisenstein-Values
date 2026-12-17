Coordinates, relations and reduction traces
===========================================

.. module:: mev.linear
   :synopsis: Rational elimination, spans, denominators and reduction records.

.. currentmodule:: mev

For an ordered list :math:`x_1,\ldots,x_m` the coordinate matrix
:math:`A` has the coordinates of :math:`x_i` in row :math:`i`.
A relation is a row :math:`c` with :math:`cA=0`. The returned relations
thus multiply the coordinate matrix on the **left**.

.. sage::

   from mev import MEV, span
   xs = [MEV(4, 1), MEV(4, 3), MEV(6, 1)]
   V = span(xs)
   V.basis()
   A = V.matrix(xs)
   A
   R = V.relations(xs)
   R
   R * A

Arbitrary lists
---------------

.. function:: span(xs, *, comparison=None)

   Form the rational span of a list of MEV expressions, keeping the
   first independent generators in input order. With ``comparison``
   supplied, use its columns to decide dependence. Import ``span``
   explicitly when the Sage linear algebra function of the same name
   is also in use.

.. currentmodule:: mev.linear

.. class:: LinearSpan(generators, model, degree, denominator=(), *, method="QQ")

   Returned by :func:`~mev.span` and :meth:`~mev.Comparison.span`. The optional
   denominator is inserted before the generators. Direct construction
   takes a map ``model(x)`` to a sparse coordinate dictionary and a
   function ``degree(key)`` on its keys.

   .. method:: append(x)

      Insert an independent generator and return ``True``. A dependent
      input returns ``False`` and leaves the basis unchanged.

   .. method:: basis()
               denominator()
               dimension()

      Give the chosen lifts, the independent denominator generators,
      or the dimension after quotienting.

   .. method:: graded_dimensions()
               coradical_basis(h, graded=False)

      Count pivots by degree or return normalized rows up to degree
      ``h``. With ``graded=True`` keep only pivots in degree ``h``.
      These degrees have a coradical interpretation when the model
      supplies the corresponding test orders.

   .. method:: reduction(x)
               reduce(x)
               coordinates(x)

      Return a :class:`~mev.Reduction`, the reduced representative, or the
      rational coordinate vector. For ``x in V``, a nonzero remainder
      gives ``False``. A direct coordinate request then raises
      :exc:`~mev.NotInSpace`.

   .. method:: matrix(xs)
               relations(xs)

      Return the coordinate matrix or the row basis of relations.
      Both follow the order of ``xs``, including repeated inputs.

      .. sage::

         from mev import xi, span
         V = span([xi(3)])
         V.append(2 * xi(3)), V.append(xi(5))
         V.coordinates(3 * xi(3) - xi(5))
         V.relations([xi(3), 2 * xi(3), xi(5)])

Reduction records
-----------------

.. currentmodule:: mev

.. class:: Reduction

   Obtain a record from ``V.reduction(x)`` or a call with ``trace=True``.
   The record stores the identity

   .. math::

      x = \sum_i c_i b_i + \ell
      \quad\text{in the chosen comparison}.

   Here :math:`b_i` lift an ordered basis, :math:`c_i` are the
   coordinates, and :math:`\ell` belongs to the denominator.

   .. attribute:: source
                  basis
                  coordinates

      Original expression, tuple of basis lifts and vector over ``QQ``.

   .. attribute:: result
                  lower

      The sum :math:`\sum c_i b_i` and the discarded term :math:`\ell`.
      For indecomposables the latter may also contain products.

   .. attribute:: method
                  steps

      Name of the comparison and the sequence of elimination steps.
      Each step has ``index``, ``column`` and ``multiplier`` fields
      for the normalized pivot row.

   .. method:: verify()

      Recompute the comparison coordinates of ``source - result - lower``
      and return whether all vanish. This checks consistency with the
      chosen comparison. A supplied matrix needs independent arithmetic
      justification.

   .. method:: terms()

      Return the nonzero pairs ``(coefficient, basis representative)``
      in basis order. The denominator contribution is recorded separately
      in ``lower``.

      .. sage::

         from mev import M, MEV
         r = M(6, 1).reduction(MEV(6, 5))
         r.terms()
         r.verify()

   .. method:: residual(digits=50, *, algorithm=None)

      Evaluate the same difference numerically. This is a diagnostic
      for the identity, subject to numerical precision and cancellation.
      The ``algorithm`` is passed to :func:`evaluate`.

   .. method:: explain()

      Return a string giving the identity, method and pivot operations.

      .. sage::

         from mev import MEV, Q
         a = MEV(4, 1)
         t = Q(8, 2).reduce(a*a + a, trace=True)
         t.result, t.lower
         t.coordinates, t.verify()
         print(t.explain())
         abs(t.residual(digits=30)) < 10**(-25)

Relations modulo products
--------------------------

Take the two orders of :math:`(4,1)` and :math:`(6,1)`. Their sum
is a shuffle product, so the images become negatives of each other
in the indecomposable quotient.

.. sage::

   from mev import MEV, Q, Qind
   xs = [MEV(4, 6, 1, 1), MEV(6, 4, 1, 1)]
   Q(10, 2).matrix(xs)
   V = Qind(10, 2)
   V.matrix(xs)
   V.relations(xs)
   t = V.reduction(sum(xs))
   t.result, t.lower, t.verify()
