Numerical evaluation in Sage
============================

.. module:: mev.numeric
   :synopsis: Real numerical evaluation of MEVs and modular periods.

.. currentmodule:: mev

Use ``x.n()`` for a Sage real number. A word can be integrated directly
before any symbolic reduction. This gives a way to check both the
normalization and the coefficients of a proposed identity.

.. sage::

   from mev import MEV, evaluate
   x = MEV(4, 6, 1, 2)
   x.n()
   evaluate(x, digits=25, algorithm="check")
   abs(x.n(prec=128) - x.simplify().n(prec=128)) < 2**(-110)

Precision and algorithms
------------------------

.. function:: evaluate(x, prec=None, digits=None, *, terms=None, algorithm=None, split=None)

   Compute a real approximation of an expression or a critical index.

   INPUT:

   - ``x`` -- an MEV expression, a word accepted by :func:`MEV`, or a
     compatible Sage multizeta. Native multizetas acquire the
     :func:`xi` normalization on conversion.
   - ``prec`` -- precision in bits, at least two. Default 53.
   - ``digits`` -- positive decimal precision. Supply only one of
     ``prec`` and ``digits``. For :math:`d` digits the return field
     has :math:`p=\lceil(d+1)\log_2(10)\rceil` bits.
   - ``terms`` -- optional positive cutoff for the Fourier or Boisan
     computation. The default uses the expression's weight and working
     precision. The Brown algorithm selects its own cutoff.
   - ``algorithm`` -- choose one of the methods below. The default
     ``None`` selects ``'fourier'``.
   - ``split`` -- positive split point for the Brown computation in
     ``'brown'`` or ``'check'``. A decimal string preserves the input
     value at high precision.

   OUTPUT:

   An element of ``RealField(p)``. The field precision describes the
   stored number. Truncation and cancellation also affect accuracy.

   .. list-table::
      :header-rows: 1
      :widths: 24 76

      * - Algorithm
        - Computation
      * - ``'fourier'``
        - Split at one. Use modular inversion on the left and integrate
          polynomial Fourier tails on the right with the tangential
          constant term.
      * - ``'boisan'``
        - Separate constant modes before integrating the decaying
          Fourier series. See :func:`boisan_value`.
      * - ``'brown'``
        - Use adaptive Brown integration for Eisenstein words, with
          default split one. Omit ``terms``.
      * - ``'check'``
        - Compare Fourier evaluation with a higher precision Brown
          computation, by default split at :math:`1.125`. Return the
          latter rounded to the target precision.

   For ``'check'`` the accepted difference is at most
   :math:`(1+|v_{\rm Brown}|)\,2^{-p}`. A larger discrepancy raises
   ``ArithmeticError``. Increase the cutoff if fixed manually, or allow
   it to be chosen automatically. Both routes share the modular
   :math:`L`-value evaluator and the inverse change of odd-word basis.

   EXAMPLES:

   .. sage::

      from mev import MEV
      x = MEV(4, 6, 8, 1, 2, 3)
      x.n(prec=100).parent()
      a = x.n(prec=100, algorithm="brown", split="1.125")
      b = x.n(prec=100, algorithm="boisan")
      abs(a - b) < 2**(-95)

   For a small residual use an absolute tolerance and increase working
   precision. A numerical check does not prove a period relation.

.. module:: mev.boisan
   :synopsis: Level-one regularization by the decaying primitive recurrence.

.. currentmodule:: mev

.. function:: boisan_value(*indices, prec=None, digits=None, terms=None)

   Apply the decaying primitive recurrence to one word, using the
   input forms of :func:`MultiEisenstein`. The recurrence removes the
   constant term of the last slot at each stage and restores the
   regularized constant contributions after integration. Use
   ``evaluate(expr, algorithm="boisan")`` for a linear combination.

   .. sage::

      from mev import boisan_value, MEV
      a = boisan_value((4, 1), (6, 2), prec=90)
      a
      abs(a - MEV(4, 6, 1, 2).n(prec=90)) < 2**(-85)

Modular values and caches
-------------------------

.. function:: modular_l_value(d, j=0, a=1, *, prec=None, digits=None, normalized=True)

   Evaluate the modular period :func:`L` for the rational cusp basis
   vector indexed by ``(d, a)``. Set ``normalized=False`` to obtain
   the ordinary Dirichlet value :math:`L(f,d+j)`. The normalizing
   factor is :math:`(d+j-1)!/(2\pi)^{d+2j+1}`.

   .. sage::

      from mev import L, modular_l_value
      modular_l_value(12, digits=18)
      modular_l_value(12, digits=18, normalized=False)
      abs(modular_l_value(12) - L(12).n()) < 2**(-50)

.. function:: clear_numerical_cache()

   Clear the shared Fourier coefficients, powers, tails, evaluations
   at one, cusp expansions, atom values and Boisan caches. This leaves
   the exact comparison tables and the default precision unchanged.

Repeated calculations
---------------------

.. data:: Values

   Shared instance of :class:`MultiEisensteinValues`. The numerical
   evaluator takes a complete word or expression as one argument.
   Use the parent :class:`MultiEisensteins` for symbolic construction.

.. class:: MultiEisensteinValues()

   Sage's unique-representation numerical evaluator. The initial
   precision is 53 bits. ``max_weight`` records the largest weight
   encountered or requested by ``update``. It does not restrict inputs.

   .. method:: __call__(indices, prec=None, *, digits=None, reverse=False, **kw)

      Evaluate with :func:`evaluate`. When both precision arguments are
      absent, use ``self.prec``. With ``reverse=True`` reverse the order
      of a pure word before evaluating, leaving the exponents unchanged.

   .. method:: batch(indices, **kw)

      Return a tuple of Sage real numbers in input order. For separate
      lists of weights and exponents see :func:`multiple_eisenstein_values`.

   .. method:: pari_eval(index, **kw)

      Evaluate a word at the requested precision and return the real
      result as a PARI object. The evaluation uses the same algorithms
      as ``Values(index, **kw)``.

      .. sage::

         from mev import Values
         Values.pari_eval((4, 1), prec=100).type()

   .. method:: update(max_weight, prec)
               reset(max_weight=0, prec=53)

      ``update`` takes the larger of each current and requested setting
      without clearing the caches. ``reset`` clears the numerical caches
      and sets both values. These choices affect the shared instance.

      .. sage::

         from mev import Values, MultiEisensteinValues
         Values is MultiEisensteinValues()
         Values.update(10, 90)
         Values(((4, 1), (6, 2))).parent()
         Values.batch([(4, 1), (4, 2)], digits=10)
         Values.reset()
