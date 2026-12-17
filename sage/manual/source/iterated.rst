Iterated Eisenstein moments
============================

.. module:: mev.iterated
   :synopsis: Moment indices, half shuffles, reflection and deconcatenation.

.. currentmodule:: mev

A letter :math:`(k,j)` in this parent stands for
:math:`\mathbb G_k(it)t^j\,dt`. Its Mellin exponent is :math:`s=j+1`.
Converting a word changes only the indices. It introduces no sign.

.. sage::

   from mev import MultiEisenstein, MultiEisenstein_iterated
   x = MultiEisenstein(4, 6, 1, 2)
   y = MultiEisenstein_iterated((4, 0), (6, 1))
   y
   y == x.iterated()
   y.composition()

Index conversion
----------------

.. function:: composition_to_iterated(u, reverse=False)

   Return the tuple of moment letters :math:`(k,s-1)` for a critical
   Mellin word ``u``. Set ``reverse=True`` to reverse their order.

.. function:: iterated_to_composition(u, reverse=False)

   Return the tuple of critical pairs :math:`(k,j+1)` for a sequence
   of moment letters. Valid powers satisfy :math:`0\leq j\leq k-2`.
   Reversing in both conversions restores the original word.

   .. sage::

      from mev import composition_to_iterated, iterated_to_composition
      u = ((4, 1), (6, 2))
      v = composition_to_iterated(u, reverse=True)
      v
      iterated_to_composition(v, reverse=True) == u

.. function:: dual_word(u)
              dual_composition(u)

   Return the reversed and reflected **Mellin index** without its sign.
   On an element, ``dual()`` includes the sign :math:`(-1)^{w/2}`.

   .. sage::

      from mev import dual_word, MEV
      u = ((4, 1), (6, 2))
      dual_word(u)
      MEV(u).dual()

.. function:: minimize_term(u, cf=1)

   Choose the lexicographically smaller of a word and its reflection.
   Return it together with the resulting coefficient. A self-reflected
   word of negative sign gives zero.

   .. sage::

      from mev import minimize_term
      minimize_term(((6, 3),))
      minimize_term(((6, 5),), 2)

Constructors and parent
-----------------------

.. function:: MultiEisenstein_iterated(*args)
              MEV_iterated(*args)

   Construct a moment from one or more pairs, or a sequence of pairs.
   Use ``MEV_iterated()`` for the empty word. The constructor accepts
   the two entries of a single pair as separate arguments.

   .. sage::

      from mev import MEV_iterated
      a, b = MEV_iterated(4, 0), MEV_iterated((6, 1))
      a * b
      a.half_product(b)
      a.dual(), b.dual()

.. class:: MultiEisensteins_iterated(base_ring=QQ)
           MEVs_iterated(base_ring=QQ)

   Aliases of :class:`MultipleEisensteinValues_iterated`.

.. class:: MultipleEisensteinValues_iterated(base_ring=QQ)

   The shuffle algebra over ``QQ`` with moment words as basis.
   A call on a pure Eisenstein expression converts it to this parent.

   .. method:: from_composition(x)
               composition(x)
               composition_on_basis(u, basering=None)

      Convert from the Mellin parent or convert back to it.
      ``composition_on_basis`` takes a tuple of moment pairs. Its
      optional base ring must be ``QQ``.

   .. method:: D_on_basis(k, u)
               D(k)
               phi_extended(u)
               phi(x)

      Compute :func:`odd_derivative` on one moment index, return its
      operator on moment elements, or compute normalized odd-word
      coordinates on an index (``phi_extended``) or an element (``phi``).

      .. sage::

         from mev import MEVs_iterated
         T = MEVs_iterated()
         T.phi_extended(((4, 0),))
         T.D_on_basis(3, ((4, 0),))

   .. method:: one_basis()
               degree_on_basis(u)
               product_on_basis(u, v)
               half_product_on_basis(u, v)
               dual_on_basis(u)
               coproduct_on_basis(u)

      Operate on moment index tuples. The unit index is ``()``.
      The degree is the sum of modular weights. The two products
      and the signed reflection return moment elements. Deconcatenation
      returns an element of the tensor square.

   .. method:: half_product(x, y)
               dual(x)
               reversal(x)
               coproduct(x)

      Parent versions of the formal operations on moment elements.

      .. sage::

         from mev import MEVs_iterated, MEV
         T = MEVs_iterated()
         x = T.from_composition(MEV(4, 6, 1, 2))
         T.composition(x)
         T.dual(x) == x.dual()
         T.half_product_on_basis(((4, 0),), ((6, 1),))

Element methods
---------------

.. class:: MultipleEisensteinValues_iterated.Element

   .. method:: composition()

      Convert each moment to its Mellin word, preserving coefficients.

   .. method:: weight()
               degree()
               length()
               depth()

      Give the largest modular weight or length of the words present,
      with zero as the default. ``degree`` and ``depth`` are aliases.

   .. method:: half_product(other)
               coproduct()
               reversal()
               antipode()

      Use the same word operations as in :doc:`elements`. The antipode
      gives reversal multiplied by :math:`(-1)^r` on length :math:`r`.

      .. sage::

         from mev import MEV_iterated
         x = MEV_iterated((4, 0), (6, 1))
         x.coproduct()
         x.antipode().composition()

   .. method:: dual()
               simplify()

      The signed dual reverses the word and replaces each power
      :math:`j` by :math:`k-2-j`. Here ``simplify()`` uses only this
      reflection and returns a moment expression.

      .. sage::

         from mev import MEV_iterated
         x = MEV_iterated((4, 2))
         x.simplify()
         x.composition().simplify()

   .. method:: simplify_full(*args, **kw)
               phi()
               is_zero()
               D(k)
               numerical_approx(*args, **kw)
               n(*args, **kw)

      Pass through ``composition()`` and call the corresponding Mellin
      method. Full reduction returns a Mellin expression or a trace.
      The other methods return odd-word coordinates, a period vanishing
      test, an odd derivative or a real approximation, respectively.
