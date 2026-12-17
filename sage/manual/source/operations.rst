Odd derivatives and single-valued lifts
========================================

.. module:: mev.operations
   :synopsis: Normalized odd-letter operations and the numerical values object.

.. currentmodule:: mev

The map ``phi()`` first expresses the input in normalized multizetas
and modular periods. It then changes the multizeta factors to ordered
odd words. A complementary cusp coordinate can obstruct the first step.
In that case use a :doc:`comparison <comparison>` or keep the period
as an Eisenstein expression.

The normalized alphabet
-----------------------

.. function:: phi_on_basis(u)

   Return ``MEV(u).phi()`` for a Mellin word. This includes any lower
   terms. The top symbol alone is available from ``MEV(u).symbol()``.

   .. sage::

      from mev import phi_on_basis, MEV
      u = ((4, 1), (6, 1))
      phi_on_basis(u)
      MEV(u).symbol()

.. function:: phi_on_multiplicative_basis(factors)

   Compute the normalized image of a product of words by multiplying
   their images and shuffling the odd letters. Each input factor must
   have an explicit image.

   .. sage::

      from mev import phi_on_multiplicative_basis, MEV
      u, v = ((4, 1),), ((6, 1),)
      p = phi_on_multiplicative_basis([u, v])
      p
      p.is_identical((MEV(u) * MEV(v)).phi())

.. function:: rho_inverse(x)

   Expand normalized odd words as ordinary ``xi`` expressions, retaining
   modular factors. A native Sage ``F_algebra(QQ)`` element first passes
   through :func:`from_f_alphabet`. This chooses representatives after
   the specialization :math:`f_2=1/24`.

   .. sage::

      from mev import rho_inverse, fword, Multizeta
      rho_inverse(fword(5, 3))
      rho_inverse(Multizeta(2).phi())

.. function:: odd_derivative(x, k)

   Delete an initial :math:`f_k` from each matching word of ``x.phi()``
   and discard all other words. Require an odd integer :math:`k\geq3`.
   The modular factors act as constants. Equivalently use ``x.D(k)``
   or ``MEVs().D(k)(x)``. The result lies in the normalized alphabet.

   .. sage::

      from mev import xi, L, odd_derivative, MEVs
      x = xi(3, 5)
      x.phi()
      odd_derivative(x, 3), x.D(5)
      x.D(5).D(3)
      MEVs().D(3)(xi(3) * L(12))

   The order matters. In this example the word begins with :math:`f_5`.
   A derivative with respect to :math:`f_3` becomes nonzero only after
   removing the initial :math:`f_5`.

.. function:: coeff_phi(u, k)
              D_on_compo(k, compo)

   The first returns the coefficient of the single letter :math:`f_k`.
   The second applies the left derivative to the normalized comparison
   of the supplied Mellin indices. It retains all tails.

   .. sage::

      from mev import coeff_phi, D_on_compo
      coeff_phi(((4, 1),), 3)
      D_on_compo(3, ((4, 1), (6, 1)))

.. function:: rho_matrix_inverse(w, r=None, *, basis=None)

   Multiply a row vector of formal :func:`Z` coordinates on the right
   by this matrix to get its coordinates in the supplied explicit
   basis. The defaults are :math:`r=\lfloor w/4\rfloor` and the basis
   of ``Z(w, r)``. A singular or nonsquare input raises ``ValueError``.

   .. sage::

      from mev import rho_matrix_inverse, Z
      B = Z(10, 2).basis()
      A = Z(10, 2, formal=True).matrix(B)
      (A * rho_matrix_inverse(10, 2, basis=B)).is_one()

The choice of lift
------------------

.. function:: single_valued_coefficients(x)

   Apply Sage's single-valued map to the **unnormalized numerators** of
   the displayed zeta lift. Return a dictionary with the
   :ref:`same coefficient keys <coefficient-keys>`. The method
   ``x.single_valued()`` reassembles the result in the MEV parent.

   The choice of lift matters. The even zeta :math:`\zeta(2)` has
   single-valued image zero. Simplifying :math:`\xi(2)` first replaces it
   by a rational constant, which the map fixes.

   .. sage::

      from mev import xi, single_valued_coefficients
      single_valued_coefficients(xi(3))
      x = xi(2)
      x == x.simplify()
      x.single_valued(), x.simplify().single_valued()

   Thus the operation depends on the expression before specializing
   :math:`f_2`. It does not descend to a map of real period classes.

For numerical computations with this module's :data:`Values` object,
see :doc:`numeric`.
