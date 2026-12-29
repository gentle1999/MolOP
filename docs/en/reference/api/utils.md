# molop.utils

Use [progress listeners](progressbar.md) to follow parsing and batch jobs.
The coordinate helpers below live in `molop.utils.functions`. Supply positions
in matching atom order and in the same unit. Positions use the rotation and
translation of the rigid transform. Displacements use only the rotation.

::: molop.utils.functions
    options:
      members:
        - find_rigid_transform
        - verify_transform_reversibility
        - transform_coords
        - invert_transform_coords
        - transform_displacements
        - invert_transform_displacements
      show_if_no_docstring: true
      docstring_style: null
