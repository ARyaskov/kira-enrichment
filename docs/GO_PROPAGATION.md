# Annotation propagation

The compiler filters annotation rows before creating direct term memberships. It follows is_a and optionally part_of edges upward within the same ontology aspect, traversing descendants before parents. Every propagation edge contributes a union into its parent. One gene contributes at most once to a term, including when several paths in the graph connect the two terms.

Regulates and has_part edges do not transfer membership. NOT records are excluded from positive membership. The current model does not implement context-aware reconciliation between positive and negative records about the same gene, nor does it implement topGO's elim or weight tests.
