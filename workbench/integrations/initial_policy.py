"""Bounded research-priority policy; no clinical efficacy prediction."""
# EVOLVE-BLOCK-START
POLICY = {
    "version": 1,
    "weights": {
        "human_evidence": 1.0,
        "lifespan_evidence": 1.1,
        "replication": 0.8,
        "mechanism": 1.2,
        "feasibility": 1.1,
        "risk": 0.9,
        "uncertainty": 0.9,
    },
    "scope": "bounded_evidence_ranking",
}
# EVOLVE-BLOCK-END
