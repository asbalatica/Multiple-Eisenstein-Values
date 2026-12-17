Adaptive integration and batch evaluation
==========================================

.. currentmodule:: mev

The low-level routines accept **two parallel sequences** and return
``mpmath`` numbers. They expose the Fourier cutoff, precision checks
and the weight-two extension. For Sage real fields and arithmetic on
formal expressions see :doc:`numeric`.

One integral
------------

.. function:: multiple_eisenstein_value(ks, ss, dps=50, *, normalization="hecke", holomorphic=False, split=1, full_output=False, workers=1, executor=None)

   Compute the regularized integral in the order of the supplied slots.

   INPUT:

   - ``ks``, ``ss`` -- equally long sequences of even weights and critical
     exponents. Each :math:`k_i\geq2` and :math:`1\leq s_i<k_i`.
   - ``dps`` -- positive integer targeting an absolute error of order
     :math:`10^{-\mathrm{dps}}`.
   - ``normalization`` -- ``'hecke'`` for :math:`\mathbb G_k` as in
     :doc:`conventions`, or ``'constant'`` to divide each form by
     :math:`-B_k/(2k)`.
   - ``holomorphic`` -- multiply the real integral by :math:`i^{\sum s_i}`
     to give the value in the :math:`\tau` coordinate.
   - ``split`` -- finite, positive real split point. Use a decimal
     string for a nonintegral value.
   - ``full_output`` -- return a :class:`MEVResult` with numerical
     diagnostics instead of the value alone.
   - ``workers`` -- number of processes for independent integration
     branches and precision checks. One runs serially. ``None`` chooses
     up to four workers.
   - ``executor`` -- optional existing process pool. The caller retains
     ownership of the pool.

   OUTPUT:

   An ``mpmath`` real or complex number, or a diagnostic record.
   Use ``mp.nstr`` to choose the number of significant digits to print.

   .. sage::

      from mev import multiple_eisenstein_value
      from mpmath import mp
      v = multiple_eisenstein_value([4, 6], [1, 2], dps=35)
      print(mp.nstr(v, 25))
      h = multiple_eisenstein_value([4], [1], dps=20, holomorphic=True)
      print(mp.nstr(h, 15))

   The weight-two extension uses the almost holomorphic form

   .. math::

      \mathbb G_2^*(it)=-\frac1{24}+\frac1{8\pi t}
         +\sum_{m\ge1}\sigma_1(m)e^{-2\pi mt}.

   At weight two the only allowed exponent is one. Logarithmic finite
   parts use the real logarithm with :math:`\log(1)=0`. The symbolic
   constructor :func:`MEV` requires weights at least four. In this
   example the single weight-two value vanishes by reflection.

   .. sage::

      from mev import multiple_eisenstein_value
      v = multiple_eisenstein_value([2], [1], dps=10, full_output=True)
      v.value == 0, v.integration_endpoint is not None

Diagnostics
-----------

.. class:: MEVResult

   Frozen record returned with ``full_output=True``.

   .. attribute:: value

      The refined real or complex number.

   .. attribute:: fourier_cutoff
                  working_dps

      The selected Fourier cutoff and working decimal precision.

   .. attribute:: truncation_bound
                  precision_delta

      The evaluated analytic majorant for truncation and the absolute
      difference between two successive precision runs. The latter
      measures numerical stability. It gives no interval certificate
      for roundoff.

   .. attribute:: integration_endpoint

      Finite upper endpoint when the word contains weight two, otherwise
      ``None``. In the weight-two case the truncation bound also includes
      the omitted endpoint tail. Refinement increases the Taylor order
      and decreases the step size.

   .. sage::

      from mev import multiple_eisenstein_value
      r = multiple_eisenstein_value([4], [1], dps=20, full_output=True)
      r.fourier_cutoff, r.working_dps
      r.truncation_bound < 1e-20, r.precision_delta < 1e-20
      r.integration_endpoint is None

Batches
-------

.. function:: multiple_eisenstein_values(requests, dps=50, *, normalization="hecke", holomorphic=False, split=1, full_output=False, workers=None, executor=None)

   Compute a list of ``(ks, ss)`` requests in input order. The accuracy,
   normalization and output options apply to every entry. Duplicate
   requests are evaluated once. With ``full_output=True`` each entry
   is a separate :class:`MEVResult`.

   With ``workers=None`` the pool size is bounded by eight, the available
   CPU count and the number of distinct requests. Each job runs its own
   integral serially. Choose ``workers=1`` for a serial batch. In scripts
   put calls that create workers under ``if __name__ == "__main__":``.

   .. sage::

      from mev import multiple_eisenstein_values
      from mpmath import mp
      jobs = [([4], [1]), ([6], [2]), ([4], [1])]
      v = multiple_eisenstein_values(jobs, dps=20, workers=1)
      len(v), v[0] == v[2]
      [mp.nstr(x, 12) for x in v]

      mp.nstr(v[0] + v[1], 12)

   The reconstructed numbers preserve their working precision. For
   arithmetic in a Sage real field use :meth:`MultiEisensteinValues.batch`
   with Mellin indices.

   .. sage::

      from mev import Values
      a, b = Values.batch([(4, 1), (6, 2)], prec=100)
      a + b

.. function:: multiple_zeta_batch(indices_list, dps=600)

   Compute ordinary multiple zeta values by splitting the integration
   path at :math:`1/2` and sharing fixed-point sums. Return a dictionary
   keyed by tuples. Entries must be nonempty sequences of positive
   integers with last entry at least two. The default targets 600
   absolute decimal places.

   These values include the full zeta numerator. Divide by
   :math:`(2\pi)^{\sum a_i}` for the normalization in :func:`xi`.

   .. sage::

      from mev import multiple_zeta_batch
      from mpmath import mp
      z = multiple_zeta_batch([(2,), (3,), (1, 2)], dps=30)
      print(mp.nstr(z[(2,)], 20))
      print(mp.nstr(z[(1, 2)], 20))
      abs(z[(1, 2)] - z[(3,)]) < 1e-25
