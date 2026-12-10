"""Simulation of digital data storage in microbial genomes.

Modules:
    codec       bytes <-> 100-nt fragments (index, payload, CRC), whitening
    rs          outer Reed-Solomon erasure code over GF(256)
    population  Wright-Fisher model of mutation, selection, drift and reading
    archive     sequence-level end-to-end demo with real reads and decoding
    experiments reproduce the report's tables and figures
    server      local web dashboard
"""

__version__ = "1.0.0"
