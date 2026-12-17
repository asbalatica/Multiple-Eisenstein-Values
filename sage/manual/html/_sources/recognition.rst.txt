Finding numerical relations
============================

.. module:: mev.recognition
   :synopsis: LLL search for rational coordinates with a second precision check.

.. currentmodule:: mev

A short integer relation can suggest a reduction before exact
coordinates are available. For example, the two outer critical values
in weight six differ by a sign. We can recover this sign numerically
and then check it in the exact comparison.

.. sage::

   from mev import MEV, M, guess_reduction
   x, y = MEV(6, 5), MEV(6, 1)
   r = guess_reduction(x, [y])
   r.coordinates, r.result
   r.is_proven
   abs(r.residual()) < 2**(-200)
   x.simplify(), y.simplify()
   M(6, 1).reduction(x).verify()

The small residual supports the candidate. The two symbolic reductions
give its exact justification in this example. The flag on the numerical
record remains ``False``.

Searching a list of periods
---------------------------

.. function:: guess_reduction(x, basis, *, prec=None, height=1000000, check_prec=None, algorithm="fourier")

   Find rational coefficients :math:`c_i` for which
   :math:`x\approx\sum_i c_i b_i`. Return a :class:`NumericalReduction`.
   The basis is an ordered iterable of actual periods. To work with
   a quotient, include the relevant lower terms in the list of lifts.
   For a filtered space use :meth:`Space.guess_reduction`.

   INPUT:

   - ``prec`` -- search precision in bits, at least 64. By default it
     is at least 160 and grows with the length of the list and the
     bit length of ``height``.
   - ``height`` -- positive integer bound on the absolute entries of
     the relation, including the coefficient of ``x`` which supplies
     the common denominator.
   - ``check_prec`` -- verification precision in bits, strictly greater
     than the search precision. By default add 96 bits.
   - ``algorithm`` -- evaluation method for the search. The second
     calculation uses ``'boisan'`` unless that was the search method,
     in which case it uses ``'fourier'``. See :func:`evaluate`.

   ALGORITHM:

   Apply LLL to a lattice of integer coefficients augmented by a
   column of rounded, scaled values. For a row :math:`(a_0,\ldots,a_m)`
   within the height bound and :math:`a_0\ne 0`, set
   :math:`c_i=-a_i/a_0`. With :math:`p` checking bits, accept the first
   row whose reevaluated residual satisfies

   .. math::

      \left|x-\sum_i c_i b_i\right|
         < \max(1,|x|)\,2^{-p+12}.

   If no row passes, the function raises ``ArithmeticError``.
   Failure leaves rational independence undecided.

   .. sage::

      from mev import MEV, xi, guess_reduction
      r = guess_reduction(MEV(6, 1), [xi(5)], height=20, prec=100)
      r.coordinates, r.bits, r.check_bits
      r.result

The candidate record
--------------------

.. class:: NumericalReduction

   .. attribute:: source
                  basis
                  coordinates
                  result

      The input expression, ordered tuple of periods, rational
      coordinate vector and corresponding linear combination.

   .. attribute:: error
                  bits
                  check_bits
                  is_proven

      The signed residual in the second calculation, both bit
      precisions and the proof flag. Records returned by
      :func:`guess_reduction` have ``is_proven=False``.

   .. method:: residual(prec=None, algorithm="boisan")

      Recompute ``source - result`` using the indicated numerical
      method, by default at ``check_bits``. The precision is in bits.

      .. sage::

         from mev import MEV, xi, guess_reduction
         r = guess_reduction(MEV(6, 1), [xi(5)])
         abs(r.error) < 2**(-200)
         abs(r.residual(prec=300, algorithm="fourier")) < 2**(-280)
