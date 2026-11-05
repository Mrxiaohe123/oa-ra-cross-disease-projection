# Gate 4D/4E public-archive decision

The source project contains Gate 4D/4E scripts, but the located versions
contain hard-coded local paths to the OA–RA workspace, an unrelated UKA/TKA
project, and local SDY998 downloads. They were inspected and intentionally not
copied into the public code archive. This prevents disclosure of private path
structure and avoids presenting a non-portable script as a reproducible public
workflow.

The original scripts remain in the local source project. A future public
release may add a path-parameterized, permission-cleared version after the
author verifies the SDY998 data-use terms and tests it from a clean checkout.
