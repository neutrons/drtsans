.. _user.corrections.blocked_beam:

Blocked Beam
============

A blocked-beam run is measured with the neutron beam blocked in front of the sample, so that the detector records only
the counts that do not come from scattering by the sample, for example detector noise and ambient background. The
run is subtracted from the data as a background. The correction is optional and is selected with the parameter
``blockedBeamRunNumber``. The sections "Subtraction" and "Several Blocked-Beam Runs" apply to all the instruments. The
section "EQSANS" and the section "GPSANS and BIOSANS" describe the processing of the blocked beam and the order of the
corrections, which are different on the two kinds of instrument.

Subtraction
-----------

The blocked beam is rebinned to the wavelength bins of the data, and then subtracted from the data, bin by bin, with
the scale factor one and without a scale uncertainty. The data :math:`I` and the blocked beam :math:`I'_{BB}` are
those obtained after the corrections that precede the subtraction on the instrument, as described in the sections
below:

.. math::

    I''(i,\lambda) = I(i,\lambda) - I'_{BB}(i,\lambda),
    \qquad
    \sigma''(i,\lambda) = \sqrt{\sigma(i,\lambda)^2 + \sigma'_{BB}(i,\lambda)^2}

Several Blocked-Beam Runs
-------------------------

``blockedBeamRunNumber`` accepts one run number, a comma-separated string of run numbers, a list of run numbers, or a
range such as ``"112345-112347"``, as the other run parameters do. All the runs are loaded and summed into one
workspace before any correction is applied. On EQSANS the proton charges of the runs are summed, so the summed counts
are normalized by the summed proton charge, which is the same as measuring for the total time of all the runs.
The background and empty-beam runs are summed in the same way.

.. code-block:: json

    {
      "configuration": {
        "blockedBeamRunNumber": "186057, 186173",
        "normalization": "Total charge"
      }
    }

On GPSANS and BIOSANS the runs of a comma-separated string are loaded one by one and summed into one workspace,
together with the logs used for the normalization (the duration and the monitor counts).

The runs must have been measured with the same instrument configuration. The software checks only that the
wavelength bands of the runs agree, and raises an error when they do not. Other differences between the runs are not
detected, and it is the responsibility of the user to supply runs that have the same configuration.

EQSANS
------

The following sections describe the corrections as implemented for EQSANS.

Order of the Corrections
^^^^^^^^^^^^^^^^^^^^^^^^

The following steps are applied in this order to the sample, and to the background run if there is one:

#. subtraction of the dark current, if ``darkFileName`` is set;
#. normalization by the neutron flux and the proton charge;
#. **subtraction of the blocked beam**;
#. masks, solid-angle correction and sensitivity correction;
#. transmission correction, background subtraction, thickness normalization and absolute scaling.

The blocked beam is subtracted after the normalization of the sample, so it must be normalized in the same way
before it is subtracted. The runs that measure the transmission are not corrected for the blocked beam.

Processing of the Blocked-Beam Run
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The blocked-beam run is loaded with the same parameters as the other runs (time-of-flight clipping, wavelength bins,
offsets). It then receives the dark-current subtraction of the data, if configured, followed by the normalization
described below. The result is stored as a workspace named ``<prefix>_EQSANS_<runs>_processed_histo`` and is reused for
the sample and for the background of the same reduction.

Normalization
"""""""""""""

For each detector pixel :math:`i` and wavelength bin :math:`\lambda` (in Å), the counts :math:`I_{BB}` of the
blocked-beam run, after the dark-current subtraction, are divided by the neutron flux spectrum :math:`\phi(\lambda)`
read from ``beamFluxFileName`` and rebinned to the wavelength bins of the data, and then by the proton charge
:math:`Q_{BB}` of the run:

.. math::

    I'_{BB}(i,\lambda) = \frac{I_{BB}(i,\lambda)}{\phi(\lambda)\, Q_{BB}}

The flux file provides the uncertainty :math:`\sigma_\phi` of the flux, and the proton charge has no uncertainty:

.. math::

    \sigma'_{BB}(i,\lambda) = \frac{1}{Q_{BB}}
    \sqrt{\left(\frac{\sigma_{BB}(i,\lambda)}{\phi(\lambda)}\right)^2
    + \left(\frac{I_{BB}(i,\lambda)\,\sigma_\phi(\lambda)}{\phi(\lambda)^2}\right)^2}

Here :math:`\sigma_{BB}` is the uncertainty of the counts. The sample is normalized in the same way, with its own
proton charge, so that both are expressed per unit of flux and per unit of proton charge.

Normalization Method
^^^^^^^^^^^^^^^^^^^^

The EQSANS blocked-beam correction is defined for the normalization by proton charge, ``"normalization": "Total
charge"``. With ``"Time"`` the reduction parameters are rejected when a blocked-beam run is given. With
``"Monitor"``, the EQSANS reduction raises a ``RuntimeError`` when the files are loaded, because it does not
support this normalization yet.

GPSANS and BIOSANS
------------------

On GPSANS and BIOSANS the blocked-beam run goes through the same chain of corrections as the sample, and the
corrected blocked beam is then subtracted from the corrected sample. The following steps are applied in this order to
the sample:

#. centering of the detector;
#. subtraction of the dark current, if ``darkFileName`` is set;
#. normalization by time or by monitor counts, as selected with ``normalization``;
#. masks, solid-angle correction and sensitivity correction;
#. **subtraction of the blocked beam**;
#. transmission correction, background subtraction, thickness normalization and absolute scaling.

The background run is prepared in the same way, the blocked beam is subtracted from it before its transmission
correction, and it is then subtracted from the sample. The subtraction is the one of the section "Subtraction",
applied to the corrected data :math:`I` and to the corrected blocked beam :math:`I'_{BB}` of these instruments. There
is no restriction on the normalization method.
