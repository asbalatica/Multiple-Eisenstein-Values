Arithmetic and element methods
==============================

.. currentmodule:: mev

.. class:: MultiEisensteins.Element

   An element of :class:`MultiEisensteins`. Construct it with
   :func:`MultiEisenstein` or one of the :doc:`explicit periods <periods>`.
   Addition combines like monomials over :math:`\mathbb Q`. In a product,
   the Eisenstein letters shuffle with their multiplicities.

   .. sage::

      from mev import MEV
      x, y = MEV(4, 1), MEV(6, 2)
      x * y
      x * x
      (x + y)**2 == x**2 + 2*x*y + y**2

   .. method:: weight()
               degree()
               length()
               depth()

      Return the maximum assigned weight or length among monomials.
      ``degree`` aliases ``weight`` and ``depth`` aliases ``length``.
      Both maxima are zero for zero and for rational constants.
      The costs add across factors.

      .. list-table::
         :header-rows: 1

         * - Factor
           - Weight
           - Length
         * - :math:`\Lambda(u)`
           - :math:`\sum k_i`
           - Number of letters
         * - ``xi(*v)`` or ``fword(*v)``
           - :math:`\sum v_i+\ell(v)`
           - :math:`\ell(v)`
         * - ``L(d,j,a)``
           - :math:`d+2j+2`
           - 2

      These costs refer to the displayed expression. Reduction may lower
      them. For example, the single ``MEV(4,2)`` is a rational number.

      .. sage::

         from mev import MEV, xi, L
         x = MEV(4, 2)
         x.weight(), x.length(), x.simplify().weight()
         y = xi(3) * L(12)
         y.degree(), y.depth(), y.filtration()

   .. method:: homogeneous_component(w, r=None)

      Keep the monomials of assigned weight ``w``, optionally restricting
      to assigned length ``r`` as well. This operates before comparison.

      .. sage::

         from mev import MEV
         x = 1 + MEV(8, 1) + MEV(4, 1)**2
         x.homogeneous_component(8)
         x.homogeneous_component(8, 2)

   .. method:: shuffle(other)
               half_product(other)

      ``shuffle`` gives the product. For two nonempty Eisenstein words
      the half product keeps the shuffles whose first letter comes from
      the left input. A unit term in a pair of words raises ``ValueError``
      for the half product.

      .. sage::

         from mev import MEV
         x, y = MEV(4, 1), MEV(6, 2)
         x.half_product(y)
         x.half_product(y) + y.half_product(x) == x.shuffle(y)

   .. method:: iterated()

      Convert a linear combination of pure Eisenstein words to
      :doc:`iterated moments <iterated>`. Scalars represent empty words.
      Explicit zeta or modular factors in this conversion raise ``ValueError``.
      The same restriction applies to reversal, antipode, coproduct and
      half product.

   .. method:: dual()
               simplify_dual()

      Reflection reverses the letters, sends :math:`s_i` to
      :math:`k_i-s_i`, and multiplies by :math:`(-1)^{\sum_i k_i/2}`.
      Explicit factors stay fixed. ``simplify_dual`` keeps the
      lexicographically smaller word with the appropriate sign and
      removes a fixed word with negative sign.

      .. sage::

         from mev import MEV
         x = MEV(4, 6, 1, 2)
         x.dual()
         x.dual().dual() == x
         (x - x.dual()).simplify_dual()
         MEV(6, 3).simplify_dual()

   .. method:: reversal()
               antipode()
               coproduct()

      Reverse the word, reverse and multiply by :math:`(-1)^r`, or
      deconcatenate at every cut including the endpoints. The coproduct
      lies in the Sage tensor square. The symbol ``#`` separates tensor
      factors. These operations act on formal words before reduction.

      .. sage::

         from mev import MEV
         x = MEV(4, 6, 1, 2)
         x.reversal()
         x.antipode()
         x.coproduct()

   .. method:: symbol()
               filtration()

      ``symbol`` returns a dictionary of coefficients in ordered odd
      letters at the maximum input length. A shorter term disappears
      from this dictionary. Mixed products of an Eisenstein word and
      explicit factors must be expanded or reduced first.
      ``filtration`` computes the largest coradical degree surviving
      comparison, with :math:`-1` for a vanishing period.

      .. sage::

         from mev import MEV
         x, y = MEV(4, 6, 1, 1), MEV(4, 6, 1, 2)
         x.symbol(), y.symbol()
         x.filtration(), y.filtration()
         (x - x.dual()).filtration()

      In particular an empty top symbol can leave a nonzero lower term.
      See :func:`correct_word` for subtraction of the top symbol.

   .. method:: simplify()

      Apply the available single, double and tabulated identities, then
      reduce supported zeta factors. Complementary cusp terms can remain
      as Eisenstein words. See :doc:`reduction` for the applicable ranges.

   .. method:: is_identical(other)
               is_formally_zero()

      Compare the formal basis coefficients or test whether the
      coefficient dictionary is empty. Neither operation needs a period
      comparison.

   .. method:: is_zero_period()
               is_zero()
               is_equal(other)

      Test whether the comparison coordinates vanish, or whether the
      difference with ``other`` has vanishing coordinates. The operators
      ``==`` and ``!=`` use period equality when formal coefficients differ.
      Missing comparison data can raise :exc:`ComparisonRequired`.

      .. sage::

         from mev import MEV, xi
         x = MEV(4, 1)
         x.is_identical(-xi(3)), x == -xi(3), x.is_equal(-xi(3))
         y = x + xi(3)
         y.is_formally_zero(), y.is_zero(), y.is_zero_period()

   .. method:: simplify_full(basis=None, *, trace=False)
               reduce_to_basis(basis=None, *, trace=False)

      Reduce in a space, a list of generators, or a callable taking the
      assigned weight and returning a basis. With no argument, use
      ``calM(self.weight(), self.length())``. Set ``trace=True`` to get
      a :class:`Reduction`. The standalone :func:`reduce_to_basis` takes
      a space name and both cutoffs.

      .. sage::

         from mev import MEV, xi
         x = MEV(4, 6, 1, 2)
         x.simplify_full()
         t = x.simplify_full([xi(3), xi(7)], trace=True)
         t.coordinates, t.verify()

   .. method:: reduce(space=None, **kw)
               coordinates(space)

      ``reduce()`` uses ``simplify()``. A space name selects the assigned
      weight and length of the input as cutoffs. Passing a :class:`Space`
      explicitly fixes both cutoffs. ``coordinates`` returns the vector
      in that space's ordered basis.

      .. sage::

         from mev import MEV, Q
         x = MEV(4, 6, 1, 2)
         x.reduce()
         x.reduce("Q")
         x.coordinates(Q(10, 2))

   .. method:: as_multizeta(*, simplify=True)
               reduce_Z(w=None, r=None, **kw)
               to_multizeta(*, basis=None)
               to_sage_multizeta(*, basis=None)
               multizeta_coefficients(*, basis=None)

      ``as_multizeta`` expresses a period using normalized multizetas and
      modular :math:`L`-values. With ``simplify=False``, expand remaining
      odd words while retaining the existing zeta factors.
      ``reduce_Z`` delegates to :func:`reduce_Z`.
      ``to_multizeta`` and its alias ``to_sage_multizeta`` give a
      polynomial over Sage's multizeta algebra. See :doc:`native`.
      ``multizeta_coefficients`` returns a dictionary of native Sage
      multizetas. See :ref:`coefficient-keys` for the scaling and basis options.

   .. method:: D(k)
               single_valued()

      Apply :func:`odd_derivative` to the normalized odd words, or apply
      Sage's single-valued map to the displayed zeta lift. See
      :func:`single_valued_coefficients` before simplifying even zeta values.

   .. method:: phi()
               phi_as_vector(w=None, r=None, *, space=None)

      ``phi`` converts an explicit reduction to the normalized
      :math:`f`-alphabet, retaining modular factors. ``phi_as_vector``
      computes coordinates in ``Z(w, r, formal=True)``, taking missing
      cutoffs from the element. A specified ``space`` takes precedence.
      With no arguments, a formally zero input gives the empty vector.
      Use the same space for every row of a matrix.

      .. sage::

         from mev import xi, Z
         z = xi(3, 5)
         z.phi()
         V = Z(10, 2, formal=True)
         z.phi_as_vector(space=V)
         V.basis()[-2:]

   .. method:: numerical_approx(prec=None, digits=None, algorithm=None, *, terms=None, split=None, **kw)
               n(prec=None, digits=None, algorithm=None, *, terms=None, split=None, **kw)

      Return a real approximation. Choose ``prec`` in bits or ``digits``
      in decimal digits. The default is 53 bits. See :func:`evaluate`
      for the algorithms, cutoff and split point.

      .. sage::

         from mev import MEV
         MEV(4, 2).n(digits=18)
