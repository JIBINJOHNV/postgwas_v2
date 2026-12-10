"""Domain-specific failures for MAGMA gene-property analysis."""


class MagmaCovarError(RuntimeError):
    """Gene Property Analysis configuration, input, execution, or output is invalid."""


__all__ = ["MagmaCovarError"]
