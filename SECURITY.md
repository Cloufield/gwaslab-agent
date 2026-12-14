# Security policy

Please report security problems privately through GitHub:
**Security → Report a vulnerability** on
[Cloufield/gwaslab-agent](https://github.com/Cloufield/gwaslab-agent/security). Do not open a
public issue for a vulnerability.

GWASLab runs locally on files you give it. Relevant problems include code execution through
crafted input files or pipeline YAML, unsafe handling of downloaded references, and command
injection through the external tools GWASLab calls (PLINK, bcftools, R and others).

Fixes are made on the latest release only.
