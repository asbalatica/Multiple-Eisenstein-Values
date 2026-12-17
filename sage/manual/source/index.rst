MultiEisenstein Reference Manual
================================

Use :func:`~mev.MultiEisenstein` to form a critical multiple Eisenstein value
(MEV) of level one. Each pair gives a modular weight and a Mellin exponent.
The result is a formal element of a shuffle algebra over :math:`\mathbb Q`.
You can reduce it to known periods, compute its coordinates in a space, or
evaluate its regularized integral numerically.

.. module:: mev
   :synopsis: Critical multiple Eisenstein values at level one.

.. sage::

   from mev import MultiEisenstein
   x = MultiEisenstein((4, 1), (6, 2))
   x
   x.simplify()
   x.n(digits=20)

.. only:: not latex

   For a first calculation, see :doc:`conventions`. Each example runs on its
   own. The **Sage** tab uses the Sage prompt and the **Python** tab uses
   Python with SageMath installed.

.. only:: latex

   Each example is self-contained. At the Sage prompt, enter the lines
   marked ``sage:`` without the prompt. To run the same commands in Python
   with SageMath installed, first run ``from sage.all import *``.

   See :doc:`conventions` for the notation used here and the
   `SageMath Reference Manual <https://doc.sagemath.org/html/en/reference/>`_
   for Sage commands.

   .. raw:: latex

      \clearpage
      \sphinxtableofcontents

Values and words
----------------

.. toctree::
   :maxdepth: 1

   conventions
   algebra
   elements
   iterated

Periods and relations
---------------------

.. toctree::
   :maxdepth: 1

   periods
   native
   operations
   reduction
   dual
   moments

Spaces and dimensions
---------------------

.. toctree::
   :maxdepth: 1

   spaces
   linear
   dimensions
   hilbert
   corners
   generated
   bases
   comparison

Numerical evaluation
--------------------

.. toctree::
   :maxdepth: 1

   numeric
   batch
   recognition

.. only:: not latex

   Indices and tables
   ------------------

   * :ref:`genindex`
   * :ref:`modindex`
   * :ref:`search`
   * `SageMath Reference Manual <https://doc.sagemath.org/html/en/reference/>`_
