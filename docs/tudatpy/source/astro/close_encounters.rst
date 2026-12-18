.. _close_encounters:

``close_encounters``
====================
Functions for the analysis of close encounters between a small body and a planet.


This module contains functions to describe a close encounter with the osculating two-body hyperbola
that matches the state of the small body relative to the encountered body: the incoming and outgoing
asymptotes, the B-plane (target plane) coordinates in a user-defined reference frame, and the capture
cross section of the encountered body.



Functions
---------
.. currentmodule:: tudatpy.astro.close_encounters

.. autosummary::

   make_b_plane

   compute_b_plane_coordinates_partials

   compute_close_approach_epoch_partials

   compute_close_approach_state_variation_matrix

   compute_b_plane_coordinates_reference_direction_partials

   compute_close_approach_b_plane_coordinates_partials

   compute_incoming_asymptote_direction

   compute_outgoing_asymptote_direction

   compute_capture_radius



.. autofunction:: tudatpy.astro.close_encounters.make_b_plane

.. autofunction:: tudatpy.astro.close_encounters.compute_b_plane_coordinates_partials

.. autofunction:: tudatpy.astro.close_encounters.compute_close_approach_epoch_partials

.. autofunction:: tudatpy.astro.close_encounters.compute_close_approach_state_variation_matrix

.. autofunction:: tudatpy.astro.close_encounters.compute_b_plane_coordinates_reference_direction_partials

.. autofunction:: tudatpy.astro.close_encounters.compute_close_approach_b_plane_coordinates_partials

.. autofunction:: tudatpy.astro.close_encounters.compute_incoming_asymptote_direction

.. autofunction:: tudatpy.astro.close_encounters.compute_outgoing_asymptote_direction

.. autofunction:: tudatpy.astro.close_encounters.compute_capture_radius




Classes
-------
.. currentmodule:: tudatpy.astro.close_encounters

.. autosummary::

   BPlaneData



.. autoclass:: tudatpy.astro.close_encounters.BPlaneData
   :members:
