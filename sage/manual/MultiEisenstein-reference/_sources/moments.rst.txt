Bernoulli moments and boundary terms
====================================

.. module:: mev.moments
   :synopsis: Horizontal moments, endpoint evaluations and adjacent collisions.

.. currentmodule:: mev

In the dual Brunault–Zudilin calculation a slot ``(k, s)`` denotes a
horizontal moment :math:`F_{k,s}`. Here :math:`k\geq 1` and :math:`s\geq 0`.
These indices can include auxiliary weights and zero exponents. For the
critical Mellin indices of :func:`MultiEisenstein` see :doc:`conventions`.

Use the horizontal convention :math:`E_j(0)=-2G_j` for even
:math:`j\geq 2`. Write :math:`h=\tau-\tau_0` and
:math:`\beta_n(t)=B_n(t)/n!`, where :math:`B_n` is the Bernoulli polynomial.

A single slot
-------------

.. function:: moment(k, s, *, at=None)

   Give the coefficients of

   .. math::

      F_{k,s}(t)=\sum_{i=0}^s \frac{h^i}{i!}\,\beta_{s-i}(t)E_{k+i}(t).

   The key is the index :math:`k+i`. Coefficients are polynomials over
   ``QQ`` in ``t`` and ``h``. Zero terms are omitted. With ``at=0`` or
   ``at=1``, specialize the polynomial and retain only even indices.
   Evaluating a slot with ``k=1`` at either endpoint raises ``ValueError``
   because :math:`E_1` has a pole there.

   .. sage::

      from mev import moment
      moment(3, 2)
      moment(3, 2, at=0)
      moment(3, 2, at=1)

   The sign changes since :math:`B_1(0)=-1/2` and :math:`B_1(1)=1/2`.

Adjacent slots
--------------

.. function:: collision_polynomials(first, second)

   For ``first=(k, s)`` and ``second=(l, b)`` return
   :math:`Q(X,Y)` and :math:`Q(X,Y-X)`, where

   .. math::

      Q(X,Y)=XY^{k-1}(X+Y)^{l-1}
         \beta_s(t+hY)\,\beta_b(t+h(X+Y)).

   .. sage::

      from mev import collision_polynomials
      collision_polynomials((2, 0), (2, 0))

.. function:: dual_collision(first, second)

   Apply the Borisov–Gunnells relation to the collision
   :math:`F_i^+F_{i+1}-F_iF_{i+1}^+`. The key ``(a, b)`` denotes
   :math:`E_a(0)E_b(t)`, with :math:`E_0=1`. The coefficient of
   ``(a, 0)`` therefore has no remaining horizontal factor.

   .. sage::

      from mev import dual_collision
      dual_collision((3, 0), (4, 0))
      dual_collision((2, 0), (2, 0))

All faces of a word
-------------------

.. function:: dual_faces(*slots)

   Pass separate pairs or one nonempty list of pairs. A word of
   length :math:`r>0` gives :math:`r+1` records. The right endpoint
   comes first, then the left endpoint, then each adjacent collision
   from left to right. Calling the function with no arguments gives
   the empty tuple.

   Each record has fields ``kind``, ``before``, ``coefficients`` and
   ``after``. The two tuples retain the untouched slots in order.
   The last slot contributes :math:`F_{k_r+1,s_r}(1)` and the first
   contributes :math:`-F_{k_1+1,s_1}(0)`. Their dictionaries have
   integer keys. For a collision, insert the output of
   :func:`dual_collision` between the two untouched tuples.

   .. sage::

      from mev import dual_faces
      right, left, col = dual_faces((3, 0), (4, 1))
      right.before, right.coefficients
      left.coefficients, left.after
      col.kind, col.coefficients[(4, 5)]
      dual_faces()

Primitives of a pair
--------------------

.. function:: pair_primitive(k1, k2)

   Compute the primitive for :math:`V(k_1,k_2;1,0)` using the formula
   of Lemma 3.2 in ``dualBZ.pdf``. Both weights must be at least three.
   The returned named tuple contains three parts.

   - ``constant`` is the rational constant.
   - ``singles[(m, j)]`` multiplies the :math:`j`-fold primitive of
     :math:`G_m-c_m` at infinity, where :math:`c_m=-B_m/(2m)`.
   - ``doubles[(m, l)]`` multiplies the integral of :math:`G_m` times
     the first primitive of :math:`G_l-c_l` from :math:`\tau` to the
     tangent at infinity.

   .. sage::

      from mev import pair_primitive
      pair_primitive(3, 4)
      p = pair_primitive(4, 6)
      p.constant, p.singles
      p.doubles
