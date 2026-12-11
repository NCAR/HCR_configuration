# HCR Run-Time and System Configuration

HCR is the NSF NCAR HIAPER Cloud Radar. It operates in the W-band. See all of [EOL's
remote sensing instruments](https://www.eol.ucar.edu/ground-based-airborne-remote-sensing-platforms)

The HCR run-time system includes 2 computers:

* The "Remote Data System" computer (`rds`), which resides in the wing pod
* The archiver computer (`archiver`), in HCR's cabin rack

The system also has a router ('hcr-router') to control network communication
into and out of HCR. Backups of the router's configuration are kept in the
[router](./router) directory of this repository.


The following document shows the data flow on/between these computers:

  [HCR_Block_Diagram.pdf](./docs/HCR_Block_Diagram.pdf)

The instrument setup resides in GitHub at:

  [GitHub/NCAR/HCR_instrument](https://github.com/NCAR/HCR_instrument)

The operations manual for starting up and running HCR is at:

  [HCR_Ops_Manual.pdf](./docs/HCR_Ops_Manual.pdf)

The manual for running the HawkEye display is at:

  [HCR_HawkEye_Manual.pdf](./docs/HCR_HawkEye_Manual.pdf)

To set up and configure the archiver computer, see:

  [ConfigureHost.md](./docs/ConfigureHost.md)

This page is published at:

  [https://ncar.github.io/HCR_configuration](https://ncar.github.io/HCR_configuration)

