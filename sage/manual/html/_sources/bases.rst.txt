Word bases, symbols and triple constraints
==========================================

.. module:: mev.bases
   :synopsis: Bases of top symbols and constrained multizeta coordinates.

.. currentmodule:: mev

A basis returned by ``V.basis()`` may contain combinations of periods.
Use ``V.word_basis()`` for individual Eisenstein representatives when
available. The top and Lyndon lists below work directly with words whose
Mellin exponents are all one.

Basis selection
---------------

.. function:: basis(name, w, r, **kw)

   Return ``Space(name, w, r, **kw).basis()`` in the order used for
   coordinates. In a quotient these elements are lifts. For example,
   changing from ``Z`` to ``QZ`` removes the lighter and shorter terms.

   .. sage::

      from mev import basis
      basis("QZ", 10, 2)
      basis("QZ", 10, 2, formal=True)

.. function:: reduce_to_basis(x, name, w, r, **kw)

   Reduce to the named space with the supplied cutoffs. The extra
   keywords initialize :class:`Space`. For a trace, call
   ``V.reduction(x)``. To supply an arbitrary list of generators,
   use ``x.reduce_to_basis(generators)``.

   .. sage::

      from mev import MEV, reduce_to_basis
      x = MEV(4, 6, 1, 2)
      reduce_to_basis(x, "calM", 10, 2)
      reduce_to_basis(x, "Q", 10, 2)

.. function:: top_basis(w, r, quotient=False)

   List the all-one words of length ``r``, up to total weight ``w``.
   With ``quotient=True`` keep only weight exactly ``w``. They represent
   the degree-:math:`r` coradical piece of the full filtered space or
   its quotient.

.. function:: lyndon_basis(w, r, quotient=False)

   Keep the top words strictly smaller in lexicographic order than
   every proper nonempty suffix. These form the top Lyndon list
   modulo products. Lower coradical degrees can add more generators.

   .. sage::

      from mev import top_basis, lyndon_basis, Qind
      top_basis(10, 2)
      top_basis(10, 2, quotient=True)
      lyndon_basis(14, 2, quotient=True)
      Qind(14, 2).graded_dimensions()

.. _individual-words:

Individual words and the first four weights
--------------------------------------------

.. module:: mev.word_basis
   :synopsis: Selection of individual words and the first four weights at fixed length.

.. currentmodule:: mev

For ``M``, ``calM``, ``Q`` and ``Qind``, the method
:meth:`Space.word_basis` selects individual words in the comparison
space, with its denominator already included. Reduction can then use the
selected words directly. The ordering is important when interpreting a
coordinate vector.

.. sage::

   from mev import Q, MEV
   V = Q(10, 2)
   V.word_basis()
   t = V.reduce_to_words(MEV(6, 4, 1, 1), trace=True)
   t.coordinates, t.verify()

.. function:: edge_words(r, t, ind=False)

   Yield index tuples at :math:`w=4r+2t` with positive ``r`` and
   :math:`0\le t\le3`. The all-one words come first. At :math:`t=3`
   there are additional words from the first cusp contribution.
   Set ``ind=True`` for the indecomposable list.

.. function:: delta_words(r, length=None)

   Yield the additional words at weight :math:`4r+6` in increasing
   block length :math:`l`. Specifying ``length`` selects one block,
   :math:`2\le l\le r`. Its words have :math:`r-l` leading copies
   of :math:`(4,1)` followed by a block beginning with :math:`(6,1)`.

   .. sage::

      from mev import edge_words, delta_words
      list(edge_words(2, 1))
      list(delta_words(2))
      list(delta_words(3, length=2))

.. function:: edge_basis(w, r, *, indecomposable=False)

   Return the MEV representatives for :math:`Q_{w,r}/C_{r-2}` at the
   first four weights :math:`4r,4r+2,4r+4,4r+6`, or the analogous
   list modulo products. In this call ``w`` is the full weight.
   Further classes may occur in :math:`C_{r-2}`. Compare the list
   length with ``V.dimension()`` before using it as a full basis.

   .. sage::

      from mev import edge_basis, Q
      Q(14, 2).edge_basis()
      [len(edge_basis(w, 3)) for w in (12, 14, 16, 18)]
      len(edge_basis(18, 3, indecomposable=True))

Binary cuts
-----------

.. function:: depth_matrix(w, r)

   Return the square rational matrix of top binary cuts at exact
   assigned weight ``w`` and length ``r``. Rows and columns follow
   ordered tuples :math:`(k_1-1,\ldots,k_r-1)` of odd indices from
   compositions of ``w`` into even parts at least four. The row of
   :math:`v` uses the concatenation of the blocks
   :math:`1\,0^{v_i-1}`. A column specifies the ordered cut lengths.

   .. sage::

      from mev import depth_matrix
      A = depth_matrix(10, 2)
      A
      A.rank()

.. function:: triple_constraints(w)

   Return ``(keys, A)`` for the linear conditions on the ordered
   three-letter coordinates of :math:`Z_{w,3}`. Column ``i`` corresponds
   to ``keys[i]``. The list only includes indices that occur in the
   constraints. A column of coefficients :math:`v` satisfies the
   conditions when :math:`Av=0`. The returned matrix is immutable.

   .. sage::

      from mev import triple_constraints
      keys, A = triple_constraints(18)
      keys[:3]
      A.dimensions(), A.rank()
      K = A.right_kernel().basis_matrix()
      (A * K.transpose()).is_zero()

   This right kernel describes admissible coordinate columns. The
   :meth:`Space.relations` method uses a left kernel because it puts
   the input expressions in rows.
