# molop.utils

用[进度监听器](progressbar.md)跟踪解析和批处理任务。下列坐标工具位于 `molop.utils.functions`。
输入的两组坐标须使用相同的原子顺序和单位。刚体变换对位置应用旋转和平移，对位移只应用旋转。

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
