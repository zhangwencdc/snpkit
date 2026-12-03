"""snpkit - portable core-genome SNP analysis toolkit.

Public helpers used across subcommands live in :mod:`snpkit.utils` and
:mod:`snpkit.align`.  The four analysis subcommands are implemented in
their own modules:

* :mod:`snpkit.shared_snp` - shared SNP discovery
* :mod:`snpkit.depth`       - coverage / depth plotting
* :mod:`snpkit.snp_status`  - SNP typing across strains
* :mod:`snpkit.extract`     - position-specific read extraction
"""

__version__ = "0.1.0"
