# Work log for PC-6820

26 December 2026, UTC. Approximate times.

- 13:44–14:06. Checked for existing issue contributions and examined the live pinwheel problem and the original rotor calculation. Compared the full torque trace with the rotation selection rule.
- 14:09–14:13. Verified the radius, thickness, gold response and acceleration convention. Applied reciprocity to cancel the extinction trace and pair the angular intensities. A first exponential moment bound used derivatives to supply a radial second moment. Replacing the derivative bound by subtracting the zero-tilt pair weight gave a stronger inertia cancellation.
- 14:13–14:16. Computed trial thermal bounds. A separate integration of the Planck spectrum disagreed with the first implementation of the Hurwitz-zeta formula. The exponential integral of x² contributes 2, replacing an erroneous 4. After correction all six integrations agreed with the ball values.
- 14:17–14:19. Wrote the signed formula, the temperature and symmetry estimates and the hub/slot comparison for varying arm fractions. Checked the signed torque against a dressed source covariance, tested mirror reversal and selection, and compared the slot residual and inverse iteration in separate matrix systems. Rechecked the current problem and prior issue list.

The analytic proof bounds a whole geometric class. The matrix diagnostics test formulas and symmetries and are not used as physical gold acceleration data.
