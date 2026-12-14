# rogtk Enhancement: Dynamic Anchor Support for Assembly

## Current Limitation

In `rogtk/src/expressions.rs`, the `assemble_sequences_expr` function takes static string anchors via kwargs:

```rust
struct AssemblyKwargs {
    start_anchor: Option<String>,  // Static string
    end_anchor: Option<String>,    // Static string
    ...
}
```

This forces us to loop over segment types when different anchors are needed, which is slow (2681 iterations in our case).

## What We Need

A new assembly expression that can accept **anchor values from columns**, not just static kwargs. This enables single `group_by` assembly with per-group anchors.

## Proposed API

```python
# Current (requires loop for different anchors):
rogtk.assemble_sequences(
    expr=pl.col('segment_seq'),
    start_anchor="AGAAGCCGTGT...",  # static
    end_anchor="ATCGTGCGGAC...",    # static
)

# New (single group_by, per-group anchors):
rogtk.assemble_sequences_with_anchors(
    expr=pl.col('segment_seq'),
    start_anchor_col=pl.col('start_meta_seq'),  # column reference
    end_anchor_col=pl.col('end_meta_seq'),      # column reference
)
```

## Implementation in Rust

The expression would need to:
1. Accept 3 input series: `[sequences, start_anchor, end_anchor]`
2. For each group, extract the anchor strings from the first row (they should be identical within a group after group_by)
3. Call existing `assemble_sequences` with those anchors

### Key Code Location

Look at `assemble_sequences_expr` in `src/expressions.rs` (lines 256-323):
- It currently takes `inputs: &[Series]` with only the sequences
- The anchors come from `kwargs: AssemblyKwargs`

The new function should:
```rust
#[polars_expr(output_type_func=output_string_type)]
fn assemble_sequences_with_anchors_expr(inputs: &[Series], kwargs: AssemblyKwargs) -> PolarsResult<Series> {
    // inputs[0] = sequences (List<String> or String)
    // inputs[1] = start_anchor (String - first value used)
    // inputs[2] = end_anchor (String - first value used)

    let sequences = inputs[0].str()?;
    let start_anchor = inputs[1].str()?.get(0).unwrap_or_default().to_string();
    let end_anchor = inputs[2].str()?.get(0).unwrap_or_default().to_string();

    // ... rest similar to existing assemble_sequences_expr
}
```

## Files to Modify

1. `rogtk/src/expressions.rs`: Add new expression function
2. `rogtk/rogtk/__init__.py`: Add Python wrapper function

## Python Wrapper Example

```python
def assemble_sequences_with_anchors(
    expr: pl.Expr,
    start_anchor_col: pl.Expr,
    end_anchor_col: pl.Expr,
    k: int = 17,
    min_coverage: int = 25,
    method: str = 'shortest_path',
    **kwargs
) -> pl.Expr:
    """Assembly with dynamic per-group anchors from columns."""
    return expr.register_plugin(
        lib=LIB,
        symbol="assemble_sequences_with_anchors_expr",
        args=[start_anchor_col, end_anchor_col],
        kwargs={
            "k": k,
            "min_coverage": min_coverage,
            "method": method,
            **kwargs
        },
        is_elementwise=False,
    )
```

## Usage Context

This is for segmented assembly of long PEtracer cassettes (2000-3000bp). Reads are split at META boundaries, and each segment has its own boundary META sequences as anchors. With dynamic anchors, we can do:

```python
segments.group_by(['umi', 'start_meta', 'end_meta']).agg(
    rogtk.assemble_sequences_with_anchors(
        expr=pl.col('segment_seq'),
        start_anchor_col=pl.first('start_meta_seq'),
        end_anchor_col=pl.first('end_meta_seq'),
        k=15,
        min_coverage=20,
    ).alias('consensus_seq')
)
```

This replaces a slow Python loop over 2681 segment types with a single vectorized Polars operation.
