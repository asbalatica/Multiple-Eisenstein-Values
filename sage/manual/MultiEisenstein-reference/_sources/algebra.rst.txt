Constructing multiple Eisenstein values
========================================

.. module:: mev.algebra
   :synopsis: The level-one shuffle algebra, its parent and its elements.

.. currentmodule:: mev

A value belongs to the Sage parent :class:`MultiEisensteins`.
The parent stores rational linear combinations of products of periods.
Multiplying two Eisenstein words expands their shuffle immediately.
Explicit zeta and modular factors remain as factors until reduction.

Constructors
------------

.. function:: MultiEisenstein(*indices)
              MEV(*indices)
              Lambda(*indices)
              MultipleEisensteinValue(*indices)

   Construct :math:`\Lambda(k_1,\ldots,k_r;s_1,\ldots,s_r)` in the
   :doc:`real convention <conventions>`. All four names refer to one function.

   INPUT:

   - ``indices`` -- pairs ``(k, s)``, a sequence of pairs, or a flat
     sequence ``k1, ..., kr, s1, ..., sr``. The entries must be integers.
     The weights are even and at least four. Each exponent satisfies
     :math:`1\leq s_i<k_i`. Empty input gives the unit.

   OUTPUT:

   A :class:`MultiEisensteins.Element`. An odd number of flat entries
   or an inadmissible letter raises ``ValueError``.

   EXAMPLES:

   .. sage::

      from mev import MultiEisenstein, MEV, Lambda
      x = MultiEisenstein((4, 1), (6, 2))
      x
      x == MEV([(4, 1), (6, 2)]) == Lambda(4, 6, 1, 2)
      MEV(), MEV([]), MEV((4, 2))

.. function:: MultiEisenstein.from_lists(weights, exponents)
              MEV.from_lists(weights, exponents)

   Pair the entries of two equally long sequences. Unequal lengths
   raise ``ValueError``. Use this form for two separate lists. In
   ``MEV((4, 6), (1, 2))`` both arguments would be read as letters.

   .. sage::

      from mev import MultiEisenstein
      MultiEisenstein.from_lists([4, 6, 8], [1, 2, 5])

.. function:: words(w, r, filtered=False)

   Yield the critical words of exact modular weight ``w`` and length
   ``r`` as tuples of pairs. With ``filtered=True`` include all smaller
   weights and lengths, starting with the empty word. The output records
   indices before imposing any relations.

   .. sage::

      from mev import words, MEV
      list(words(4, 1))
      list(words(4, 1, filtered=True))
      sum(1 for u in words(10, 2))
      [MEV(u) for u in words(8, 2) if u[0] == (4, 1)]

.. currentmodule:: mev.algebra

.. function:: word(*args)

   Validate the input and return a tuple of pairs of Python integers.
   This module function accepts the same indices as :func:`~mev.MEV`.
   It is useful when passing single words to routines that operate
   directly on their indices, such as :func:`~mev.correct_word`.

   .. sage::

      from mev.algebra import word
      word(4, 6, 1, 2)

.. currentmodule:: mev

The parent
----------

.. class:: MEVs(base_ring=QQ)
           MultipleEisensteinValues(base_ring=QQ)

   Aliases of :class:`MultiEisensteins`.

.. class:: MultiEisensteins(base_ring=QQ)

   The level-one shuffle algebra over the rational field. The only
   supported base ring is ``QQ``. Calling the parent on pairs constructs
   a word. A scalar is a multiple of the unit. Sage multizetas and
   iterated Eisenstein elements have their own conversions.

   .. sage::

      from mev import MultiEisensteins, MEVs, MEV
      E = MultiEisensteins(QQ)
      E
      E is MEVs() is MEV(4, 1).parent()
      E((4, 1)) * E((6, 2))
      E(3) == 3 * E.one()

   .. method:: eisenstein(*args)
               xi(*args)
               fword(*args)
               L(d, j=0, a=1)

      Construct an Eisenstein word, a normalized multizeta, an ordered
      odd word, or a modular period in this parent. See :doc:`periods`
      for the normalizations and index ranges.

   .. method:: from_multizeta(x)
               from_f_alphabet(x)

      Convert a native Sage element using :func:`from_multizeta` or
      :func:`from_f_alphabet`, respectively.

   .. method:: iterated(x)
               iterated_on_basis(u)
               half_product(x, y)
               phi(x)

      Convert a pure word sum to moments, take the left half shuffle,
      or compute normalized :math:`f`-coordinates. These are parent
      versions of the corresponding :doc:`element methods <elements>`.
      ``iterated_on_basis`` accepts a tuple of Mellin pairs or a pure
      Eisenstein basis index.

   .. method:: D(k)

      Return the operator ``x -> odd_derivative(x, k)`` on explicit
      periods. See :func:`odd_derivative` for the permitted odd letters.

   .. method:: one_basis()
               degree_on_basis(m)
               product_on_basis(m, n)

      Return the index of the unit, the assigned weight of a basis
      index, or the product of two basis monomials. Here ``m`` and ``n``
      are internal indices obtained from ``support()``. Each is a sorted
      tuple of tagged factors. The tags ``E``, ``Z``, ``F`` and ``L``
      identify Eisenstein words, zeta values, odd words and cusp periods.

      .. sage::

         from mev import MEVs
         E = MEVs()
         m = E((4, 1)).support()[0]
         m, E.one_basis(), E.degree_on_basis(m)
         E.product_on_basis(m, m)

   .. method:: some_elements()

      Return a tuple of sample elements, including zero, the unit,
      Eisenstein expressions and explicit periods.

   .. method:: space(name, w, r, **kw)
               dimension(w, r, space="calM", **kw)
               hilbert_polynomial(w, space="calM", **kw)
               hilbert_poly(w, space="calM", **kw)
               hilbert_polynomials(w, space="calM", **kw)
               hilbert_series(w, space="calM", **kw)
               coradical_polynomial(w, r, space="calM", **kw)

      Construct a :class:`Space`, compute its dimension, or compute
      :func:`hilbert_polynomial` at weight ``w``. The default space for
      the dimension and polynomial methods is :func:`calM`.

      .. sage::

         from mev import MEVs
         E = MEVs()
         E.space("Q", 10, 2)
         E.dimension(10, 2), E.dimension(10, 2, space="Q")
         E.hilbert_polynomial(10)

   .. method:: basis_data(basering, w, r=None, *, space="calM", **kw)
               basis_filtration(w, r=None, reverse=False, *, space="calM", **kw)

      Return an iterator over basis representatives, or a list ordered by
      increasing coradical degree. The first call requires ``basering=QQ``.
      Both default to :math:`r=\lfloor w/4\rfloor`. Set ``reverse=True``
      to reverse the filtration list.

      .. sage::

         from mev import MEVs
         E = MEVs()
         list(E.basis_data(QQ, 10, 2, space="Q"))
         E.basis_filtration(8)

   .. method:: basis_brown(w, r=None, *, space="Z")

      Express the chosen basis of :func:`Z` or :func:`S` using normalized
      Hoffman words and products of modular values. Each numerator
      must be in the range of Sage's basis tables.

      .. sage::

         from mev import MEVs, Z
         b = MEVs().basis_brown(10, 2)
         len(b), Z(10, 2).matrix(b).rank()

   .. method:: algebra_generators(w, r=None)

      List lifts from :func:`Qind` of exact weight ``w``, in positive
      lengths up to ``r`` (default :math:`\lfloor w/4\rfloor`).
      The module function :func:`algebra_generators` gives cumulative
      counts by coradical degree.

      .. sage::

         from mev import MEVs
         MEVs().algebra_generators(10)
