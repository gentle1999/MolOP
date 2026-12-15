from molop.io.base_models.SearchPattern import MolOPPattern


class FCHKPatterns:
    HEADER = MolOPPattern(
        content_pattern=(
            r"(?P<title>[^\r\n]*)(?:\r\n?|\n)"
            r"(?P<method_line>[^\r\n]*)(?:\r\n?|\n)"
        ),
        description="Formatted checkpoint title and job, method and basis line.",
    )
    NMR_ROUTE = MolOPPattern(
        content_pattern=r"(?i)\bNMR\s*=\s*(?P<options>\([^)]*\)|[^\s]+)",
        description="Gaussian NMR route options stored in a formatted checkpoint.",
    )


fchk_patterns = FCHKPatterns()
