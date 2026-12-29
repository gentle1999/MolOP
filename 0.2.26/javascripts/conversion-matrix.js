// Without JavaScript the primary table still links to each writer's contract.
(() => {
  const root = document.getElementById("conversion-matrix");
  if (!root || !window.HTMLDialogElement) return;
  const {modes, columns, matrix, profiles, examples, samples, readers, labels, en} =
    JSON.parse(root.querySelector("#cm-data").textContent);
  const input = name => root.querySelector('[name="' + name + '"]');
  const profile = input("profile");
  const target = input("target");
  const api = input("api");
  const reader = input("reader");
  const sampleTarget = input("example-target");
  const sampleApi = input("example-api");
  const panel = root.querySelector("#examples");
  const dialog = root.querySelector("dialog");
  const field = key => dialog.querySelector("#cm-" + key);
  const entry = (pair, mode) => pair[mode] || pair.frame;
  const link = (kind, id, dst, mode) => "#" + [kind, id, dst, mode].join("-");
  const nameOf = id => profiles[id][en ? "label_en" : "label_zh"];
  const apiName = mode => api.querySelector('[value="' + mode + '"]').textContent;
  const code = text => {
    const element = document.createElement("code");
    element.textContent = text;
    return element;
  };
  const fields = value => code(value.split(" ").join(", "));
  function supplied(id) {
    const p = profiles[id];
    if (!p.fields) return [en ? "No frame fields" : "未提供帧字段"];
    const items = [fields(p.fields)];
    if (p.mo_fields) items.push(" · wavefunction → ", fields(p.mo_fields));
    if (id === "graph") items.push(en ? " (no conformer)" : "（不含构象）");
    return items;
  }

  const column = input("column");
  const need = input("need");
  const profileApi = input("profile-api");
  const trials = root.querySelector("#profiles");
  const grid = root.querySelector(".cm-grid");
  const columnIds = Array.from(grid.tHead.querySelectorAll("[data-col]"), th => th.dataset.col);
  const writerLink = (key, part) => "#writer-" + key + "-" + part + "-" + api.value;
  const modeName = item => item.target + " · " + item[en ? "label_en" : "label_zh"];
  function filter() {
    const shown = new Set();
    let count = 0;
    for (const row of grid.tBodies[0].rows) {
      const key = row.dataset.mode;
      const item = modes[key];
      const visible = !target.value || target.value === item.target;
      for (const a of row.querySelectorAll("[data-part]")) {
        a.href = writerLink(key, a.dataset.part);
        a.setAttribute("aria-haspopup", "dialog");
      }
      let match = false;
      for (const cell of row.querySelectorAll("[data-col]")) {
        const id = cell.dataset.col;
        const passes = item[id] && item[id].includes(need.value);
        const a = cell.querySelector("a");
        if (a) a.hidden = !passes;
        if (visible && (!column.value || column.value === id) && passes) {
          shown.add(id);
          match = true;
        }
      }
      row.hidden = !match;
      if (match) count++;
    }
    for (const cell of grid.querySelectorAll("[data-col]")) {
      cell.hidden = !shown.has(cell.dataset.col);
    }
    root.querySelector(".cm-scroll").hidden = !count;
    root.querySelector("#cm-empty").hidden = !!count;
    root.querySelector("output").value = count + (en ? (count === 1 ? " mode" : " modes") : " 种方式");
  }

  function compareProfiles() {
    const id = profile.value;
    const body = trials.querySelector("tbody");
    body.replaceChildren();
    trials.querySelector("#cm-profile-fields").replaceChildren(...supplied(id));
    for (const [dst, pair] of Object.entries(matrix[id])) {
      const item = entry(pair, profileApi.value);
      const row = body.insertRow();
      row.insertCell().append(code(dst));
      row.insertCell().textContent = labels[item.default][1];
      row.insertCell().append(outcomeLink("fields", id, dst, profileApi.value, item.route, nameOf(id)));
    }
  }

  function outcomeLink(kind, id, dst, mode, route, caption) {
    const anchor = document.createElement("a");
    anchor.dataset.route = route;
    anchor.href = link(kind, id, dst, mode);
    anchor.textContent = labels[route][1];
    anchor.setAttribute("aria-haspopup", "dialog");
    anchor.setAttribute("aria-label", caption + " → " + dst + " · " + anchor.textContent);
    return anchor;
  }

  function compare() {
    const ids = readers[reader.value];
    const dst = sampleTarget.value;
    const body = panel.querySelector("tbody");
    body.replaceChildren();
    let ready = 0;
    for (const id of ids) {
      const item = samples[id];
      const {route} = entry(examples[id][dst], sampleApi.value);
      if (route !== "missing_data") ready++;
      const row = body.insertRow();
      const caption = item.sample.split("/").pop();
      row.insertCell().append(code(caption));
      row.insertCell().textContent = item.atom_count;
      row.insertCell().append(outcomeLink("convert", id, dst, sampleApi.value, route, caption));
    }
    panel.querySelector("#cm-summary").textContent = en ?
      ready + " of " + ids.length + " examples produce output with the listed options." :
      ids.length + " 份样例中有 " + ready + " 份能按所列方式写出。";
  }

  function showRow(key, ...content) {
    const dd = field(key);
    dd.replaceChildren(...content);
    dd.hidden = dd.previousElementSibling.hidden = !content.length;
  }

  function profileCode(id, dst, asFile, options = "") {
    const p = profiles[id];
    const writer = asFile ? "write" : "write_frame";
    const lines = [
      "from types import SimpleNamespace",
      "from molop.io.codec_registry import " + writer,
      "from molop.io.codec_exceptions import MissingExportData",
    ];
    if (!p.fields) {
      lines.push("", "frame = SimpleNamespace()");
    } else if (["geometry", "state"].includes(id)) {
      lines.push("", "frame = SimpleNamespace(",
        '    atom_symbols=["O", "H", "H"],',
        dst === "cp2kinp" && options.includes("potential=") ?
          "    coords=[[6, 6, 6], [6, 6.76, 6.59], [6, 5.24, 6.59]]," :
          "    coords=[[0, 0, 0], [0, 0, 0.96], [0.929422, 0, -0.240365]],");
      if (id === "state") lines.push("    charge=0, multiplicity=1,");
      lines.push(")");
    } else {
      lines.push("from molop import AutoFileParser", "",
        "example = AutoFileParser(" + JSON.stringify(p.sample) + ")[-1]");
      if (id === "network") lines.push("example.reconstruct_periodic_bonds().require_success()");
      lines.push('names = "' + p.fields + '".split()',
        "frame = SimpleNamespace(**{k: getattr(example, k) for k in names})");
      if (id === "graph") lines.push("from rdkit import Chem", "frame.rdmol = Chem.Mol(frame.rdmol)",
        "frame.rdmol.RemoveAllConformers()");
      if (p.mo_fields) lines.push('keep = "' + p.mo_fields + '".split()',
        "frame.wavefunction = SimpleNamespace(",
        "    **{k: getattr(example.wavefunction, k) for k in keep}", ")");
    }
    if (asFile) lines.push("job = SimpleNamespace(frames=[frame])");
    const args = [JSON.stringify(dst), asFile ? "job" : "frame"];
    if (options) args.push(...options.split(/, (?=[a-z_]+=)/));
    const call = args.join(", ").length < 50 ? args.join(", ") : "\n        " + args.join(",\n        ") + ",\n    ";
    lines.push("try:", "    text = " + writer + "(" + call + ")",
      "    print(bool(text))", "except MissingExportData as error:", "    print(error.fields)");
    return lines.join("\n");
  }

  function sampleCode(item, dst, asFile, options, supplement = false) {
    const args = [JSON.stringify(dst), asFile && "frame=" + item.frame, options].filter(Boolean);
    const receiver = asFile ? "job" : "job[" + item.frame + "]";
    const parser = item.reader === "smi" ? "AutoMemoryParser" : "AutoFileParser";
    const path = item.sample + (item.reader === "smi" ? "\n" : "");
    const read = [JSON.stringify(path), item.parse_options, supplement && "sidecars=True"].filter(Boolean);
    return ["from molop import " + parser,
      "job = " + parser + "(" + read.join(", ") + ")",
      "source = " + receiver,
      "check = source.check_export(" + args.join(", ") + ")",
      'print("preflight", check.status)',
      "result = source.format_transform(check, return_report=True)",
      "print(result.status, result.missing, result.warnings)",
      "if result.failure:\n    print(result.failure.hint)"
    ].join("\n");
  }

  function fieldDetails(item, id) {
    const source = item.sources[id];
    const args = item.overrides[id];
    const parts = source ? [code(source)] : [];
    if (args && args !== source) {
      if (source) parts.push(en ? " · Arguments " : " · 可传 ");
      parts.push(code(args));
    }
    return parts;
  }

  function modeNote(item) {
    if (item.target === "vaspinp") {
      const sampling = item.mode === "spacing" ?
        (en ? "Set a positive KSPACING in INCAR and omit kpoints." : "在 INCAR 中指定正数 KSPACING，省略 kpoints。") :
        (en ? "Supply kpoints on the frame or as an argument." : "通过帧属性或 kpoints 参数提供采样设置。");
      return sampling + (en ?
        " Pass cell= if needed. Supply local potentials before running VASP. Set require_potcar=True to check for them." :
        "缺少晶胞时可传 cell。运行前需补齐本地 POTCAR，可用 require_potcar=True 检查。");
    }
    if (item.target === "sdf" && item.properties) return en ?
      "With RDKit, use embed_populations, embed_bond_orders or embed_nmr to include available properties. Verify the atom order and any inferred bonds." :
      "使用 RDKit 时可用 embed_populations、embed_bond_orders 或 embed_nmr 写入已有属性。请核对原子顺序和重建的成键关系。";
    if (!profiles[item.profile].fields) return en ?
      "This example needs only the supplied arguments. The frame has no attributes." :
      "这个示例只传入写出参数，帧中无需提供任何字段。";
    if (item.mode === "graph") return en ?
      "The graph supplies the elements, charges and bonds. A conformer is optional." :
      "分子图已包含元素、形式电荷和成键信息，可无构象。";
    if (item.mode === "infer") return en ?
      "Check the reconstructed bonds and bond orders. One repeat of a polymer may not form a finite molecule." :
      "重建后请核对键和键级。高分子的一个重复单元可能只含分子片段。";
    if (item.target === "gjf" && item.mode === "job") return en ?
      "Use a route or a method and basis set. Geom=Check needs the electronic state. Geom=AllCheck reads it from the checkpoint. For connectivity, supply a graph or let MolOP infer one for the requested state." :
      "可用路由段或一组方法和基组。Geom=Check 仍需电荷和多重度，Geom=AllCheck 从检查点读取。写连接表时可提供分子图，缺图时按本次电子态重建。";
    if (item.target === "orcainp") return en ?
      "Pass keywords or both method and basis_set. A saved ORCA request can supply the instructions. Memory and processor counts alone cannot start a new job." :
      "可以传 keywords，一起传 method 和 basis_set，或沿用原有 ORCA 指令。仅设置内存和核数无法新建计算任务。";
    if (item.target === "psi4inp") return en ?
      "A saved driver works without psi4_options. Use method and basis_set for a new job. A molecule block written on its own contains no calculation task." :
      "已有 drivers 时可省略 psi4_options。新建任务可传 method 和 basis_set。单独写回原生分子块时不会添加计算任务。";
    if (item.mode === "job") return en ?
      "Reuse the target program’s job settings or supply a method and basis set. The example also supplies charge and multiplicity." :
      "可以复用目标程序的计算指令，也可以指定方法和基组。示例还在写出时补入了电荷和多重度。";
    if (item.mode === "quickstep") return en ?
      "Pass all three electronic settings. An isolated molecule needs a box with pbc=(False, False, False). With no state attributes the default is neutral with the lowest spin allowed by parity. Explicit unknowns need values." :
      "新任务须传入方法、基组和赝势。孤立分子也用计算盒，设 pbc=(False, False, False)。省略电荷和多重度属性时默认中性并按电子数奇偶取最低自旋，显式为 None 时需补齐。";
    if (item.mode === "reuse") return en ?
      "Keep the CP2K sections. Supply a replacement if you removed a declared cell. A cell needs known periodic axes." :
      "保留 CP2K 输入段。原有计算盒被移除时需补回。使用计算盒时须明确周期方向。";
    if (item.mode === "template") return item.target === "cp2kinp" ?
      (en ? "Use structure_only=True without electronic settings. Complete the template before running it." :
        "只传 structure_only=True 和几何相关选项，不要同时传入电子结构设置。运行前须补全模板。") :
      (en ? "A bare route marker, optionally with a print level, makes a template. Add the calculation instructions before running Gaussian." :
        "只有 # 或另带打印级别的路由会生成模板。运行 Gaussian 前须补全计算指令。");
    if (item.mode === "cell") return en ?
      "Supply a cell on each frame or pass cell= for all selected frames. Cartesian positions stay fixed. Either title or coordinate_mode may be set independently." :
      "可使用帧内晶胞，也可用 cell= 为所选帧指定晶胞。笛卡尔位置保持不变。title 和 coordinate_mode 可分别指定。";
    if (item.target === "molden" && item.mode === "modes") return en ?
      "Pair every frequency with its Cartesian displacement. Intensities are optional. To include Raman activities, supply the IR intensity column as well." :
      "每个频率都要有对应的笛卡尔位移。可以省略强度表。若要写拉曼活性，还需提供红外强度列。";
    if (item.target === "cube") {
      if (item.mode === "grid") return en ?
        "Use the frame grid or pass grid=. The sampled values, origin and three step vectors must describe the same field." :
        "使用帧中的网格或传入 grid=。场值、原点和三个步进向量须描述同一份网格。";
      const msg = en ?
        "Sample real Gaussian orbitals in the geometry’s reference axes. Use spacing and padding, or specify origin, axes and shape together." :
        "在与几何匹配的坐标系中采样实数高斯轨道。可用 spacing 和 padding，或一起指定 origin、axes 和 shape。";
      if (item.mode === "orbital") return msg + (en ? " Orbital indices start at zero. This mode needs no occupations." : "轨道编号从 0 开始，采样单个轨道无需占据数。");
      if (item.mode === "spin") return msg + (en ?
        " Spin density needs alpha and beta channels or a closed shell." :
        "自旋密度要求明确的 α、β 自旋通道，或能确定为闭壳层。");
      return msg;
    }
    if (item.target === "xyz") return en ?
      "Cell and PBC are only used to update an existing extended XYZ comment." :
      "只有已有扩展 XYZ 注释含晶胞或周期信息时，才会更新对应字段。";
    return "";
  }

  function openMode(key, part, mode) {
    const item = modes[key];
    const dstLink = document.getElementById("to-" + item.target);
    const definitions = dstLink.closest("tr").cells;
    field("contract").hidden = false;
    field("observed").hidden = true;
    field("title").textContent = modeName(item);
    field("api").textContent = apiName(mode);
    const focus = field("focus");
    focus.hidden = part === "mode";
    if (part === "args") {
      focus.textContent = en ? "Arguments you can pass to this writer" : "写出时可传入的参数";
    } else if (part !== "mode") {
      const must = item[part].startsWith("required");
      const level = en ? (must ? "Required" : "Optional") : (must ? "必需" : "可选");
      const extra = item[part].endsWith("+") ? (en ? " · Can be passed at export" : " · 可在写出时传入") : "";
      focus.replaceChildren(columns[part][0] + " · " + level + extra + " ", ...fieldDetails(item, part));
    }
    for (const [key, prefix] of [["must", "required"], ["may", "optional"]]) {
      const lines = [];
      for (const id of columnIds) {
        if (!item[id].startsWith(prefix)) continue;
        const line = document.createElement("div");
        const name = columns[id][0] + (item[id].endsWith("+") ? "⁺" : "");
        line.append(name + " ", ...fieldDetails(item, id));
        lines.push(line);
      }
      showRow(key, ...lines);
    }
    showRow("mandatory", ...(item.required_args ? [fields(item.required_args)] : []));
    showRow("arguments", ...(item.optional_args ? [fields(item.optional_args)] : []));
    const aliases = Object.entries(item.aliases).map(([alias, key]) => alias + " → " + key);
    showRow("aliases", ...(aliases.length ? [code(aliases.join(", "))] : []));
    field("note").textContent = modeNote(item);
    field("note").hidden = !field("note").textContent;
    field("action").textContent = en ? "Try this export" : "试写示例";
    field("example").textContent = profileCode(item.profile, item.target, mode === "file", item.example_options);
    field("extra").hidden = true;
    field("guidance").hidden = false;
    field("guidance").open = false;
    field("data-notes").innerHTML = definitions[1].innerHTML;
    field("option-notes").innerHTML = definitions[2].innerHTML;
    finishDialog(null, dstLink);
  }

  function openPair(kind, id, dst, mode) {
    field("observed").hidden = false;
    field("contract").hidden = field("guidance").hidden = true;
    const primary = kind === "fields";
    const data = entry((primary ? matrix : examples)[id][dst], mode);
    const item = primary ? profiles[id] : samples[id];
    const asFile = mode === "file";
    const dstLink = document.getElementById("to-" + dst);
    const requirements = dstLink.closest("tr").cells;
    field("title").textContent = (primary ? nameOf(id) : item.reader) + " → " + dst;
    field("api").textContent = apiName(mode);
    field("outcome").textContent = labels[data.route][1];
    field("outcome").dataset.route = data.route;
    // Reuse the generated requirements and the localized format notes.
    field("required").innerHTML = requirements[1].innerHTML;
    field("options").innerHTML = requirements[2].innerHTML;
    const srcLink = primary ? null : document.getElementById("from-" + item.reader);
    showRow("fields", ...(primary ? supplied(id) : []));
    showRow("file");
    if (!primary) {
      const detail = document.createElement("span");
      if (item.reader === "xtbout" && id !== "xtbout") {
        detail.textContent = +item.atom_count ?
          (en ? "This log gives the final coordinates." : "这份日志提供了末帧坐标。") :
          (en ? "This log has no complete position table." : "这份日志没有完整的坐标表。");
      } else if (id === "xyz_lattice") {
        detail.textContent = en ? "An extended XYZ with a lattice, one periodic axis and a polyacetylene repeat." :
          "扩展 XYZ 提供晶胞、一个周期方向和聚乙炔的重复单元。";
      } else {
        detail.innerHTML = srcLink.closest("tr").cells[1].innerHTML;
      }
      showRow("file", code(item.sample + " · frame=" + item.frame), detail);
    }

    function outcome(status, missing) {
      const result = [labels[status][1]];
      if (missing) result.push(" · ", fields(missing));
      return result;
    }
    showRow("default", ...outcome(data.route === "inferred" ? "inferred" : data.default, data.default_missing));
    showRow("configured", ...(data.options ?
      [code(data.options), " · ", ...outcome(data.configured, data.missing)] : []));
    showRow("geometry", ...(data.structure_only ?
      [code("structure_only=True"), " · ", ...outcome(data.structure_only, data.structure_only_missing)] : []));
    showRow("losses", ...(data.losses ? [fields(data.losses)] : []));
    showRow("zeros", ...(data.placeholders ? [fields(data.placeholders)] : []));
    showRow("sidecars", ...(data.sidecars ?
      [code("sidecars=True"), " · ", ...(data.sidecar_options ? [code(data.sidecar_options), " · "] : []),
        ...outcome(data.sidecars, data.sidecars_missing)] : []));
    const notes = [];
    if (data.route === "inferred") {
      notes.push(en ? "Graph reconstruction succeeded for these coordinates. Check connectivity and bond orders." :
        "这组坐标已成功重建有限图。请核对连接关系和键级。");
    }
    if (data.missing === "graph") {
      notes.push(en ? "Preflight does not reconstruct bonds. This export needs a finite molecular graph. A periodic repeat can contain only part of a molecule." :
        "预检不会重建成键关系。这次写出需要有限分子图，周期重复单元可能只含分子的一部分。");
    }
    if (data.warnings?.includes("default_periodicity")) {
      notes.push(en ? "The template omits PERIODIC. Set the axes before running CP2K." :
        "模板省略 PERIODIC。运行 CP2K 前请明确周期方向。");
    }
    if (data.warnings?.includes("cml_coordination")) {
      notes.push(en ? "Coordination bonds and hydrogen counts can change on import." :
        "下游软件读入时可能改变配位键和氢原子数。");
    }
    if (data.warnings?.includes("smi_spin")) {
      notes.push(en ? "SMILES readback changes the spin multiplicity. Consider SDF." :
        "SMILES 读回时自旋多重度发生变化。需要保留自旋时可用 SDF。");
    }
    if (data.default === "template" && dst === "gjf") {
      notes.push(en ? "The default # route is empty. Set the method and basis before running." :
        "默认路由只有 #，计算前请指定方法和基组。");
    }
    if (data.warnings?.includes("missing_potcar")) {
      notes.push(en ? "This directory still needs a local POTCAR in POSCAR species order before you run VASP." :
        "运行 VASP 前还需按 POSCAR 的物种顺序补齐本地 POTCAR。");
    }
    if (data.route === "settings" && ["gjf", "orcainp", "psi4inp", "qcheminp"].includes(dst)) {
      notes.push(en ? "These settings start a new single-point job. Check the method, basis and spin." :
        "这些设置会新建单点任务。请核对方法、基组和自旋。");
    }
    field("note").textContent = notes.join(" ");
    field("note").hidden = !notes.length;
    const options = data.route === "geometry" ? "structure_only=True" : data.options;
    field("action").textContent = primary ?
      (en ? "Try the same fields" : "用这些字段试写") : (en ? "Check and render in memory" : "预检后在内存中试写");
    field("example").textContent = primary ?
      profileCode(id, dst, asFile, options) : sampleCode(item, dst, asFile, options);
    field("extra").open = false;
    field("extra").hidden = !data.sidecars;
    field("supplement").textContent = data.sidecars ?
      sampleCode(item, dst, asFile, data.sidecar_options, true) : "";
    finishDialog(srcLink, dstLink);
  }

  function finishDialog(srcLink, dstLink) {
    const footer = dialog.querySelector("footer");
    footer.replaceChildren();
    for (const [original, caption] of [
      [srcLink, en ? "Read " : "读取 "], [dstLink, en ? "Write " : "写出 "]
    ]) {
      if (!original) continue;
      const anchor = document.createElement("a");
      anchor.href = original.href;
      anchor.textContent = caption + original.textContent;
      footer.append(anchor);
    }
    if (!dialog.open) dialog.showModal();
    dialog.scrollTop = 0;
  }

  function locate() {
    const hash = location.hash;
    if (hash === "#examples") panel.open = true;
    if (hash === "#profiles") trials.open = true;
    const writer = /^#writer-(\w+-\w+)-(\w+)-(file|frame)$/.exec(hash);
    if (writer && Object.hasOwn(modes, writer[1])) {
      const [, key, part, mode] = writer;
      const item = modes[key];
      if (part === "mode" || part === "args" || (Object.hasOwn(columns, part) && item[part])) {
        api.value = mode;
        if (target.value && target.value !== item.target) target.value = "";
        filter();
        openMode(key, part, mode);
        return;
      }
    }
    const match = /^#(fields|convert)-(\w+)-(\w+)-(file|frame)$/.exec(hash);
    const [, kind, id, dst, mode] = match || [];
    const rows = kind === "fields" ? matrix : examples;
    if (!match || !Object.hasOwn(rows, id) || !Object.hasOwn(rows[id], dst)) {
      if (dialog.open) dialog.close();
      return;
    }
    if (kind === "fields") {
      trials.open = true;
      if (profile.value !== id || profileApi.value !== mode) {
        profile.value = id;
        profileApi.value = mode;
        compareProfiles();
      }
    } else {
      panel.open = true;
      if (reader.value !== samples[id].reader || sampleTarget.value !== dst || sampleApi.value !== mode) {
        reader.value = samples[id].reader;
        sampleTarget.value = dst;
        sampleApi.value = mode;
        compare();
      }
    }
    openPair(kind, id, dst, mode);
  }

  for (const select of [target, column, need, api]) select.addEventListener("change", filter);
  root.querySelector("#cm-reset").addEventListener("click", () => {
    target.value = column.value = need.value = "";
    api.value = "frame";
    filter();
    root.querySelector(".cm-scroll").scrollTo(0, 0);
  });
  for (const select of [profile, profileApi]) select.addEventListener("change", compareProfiles);
  for (const select of [reader, sampleTarget, sampleApi]) select.addEventListener("change", compare);
  root.querySelector(".cm-filters").hidden = panel.hidden = trials.hidden = false;
  // Older browsers dispatch backdrop events on the dialog itself. Require
  // both ends of the click to be outside so dragging selected text stays safe.
  if (!("closedBy" in dialog)) {
    const onBackdrop = event => {
      if (event.target !== dialog) return false;
      const {left, right, top, bottom} = dialog.getBoundingClientRect();
      return event.clientX < left || event.clientX >= right ||
        event.clientY < top || event.clientY >= bottom;
    };
    let startedOutside = false;
    dialog.addEventListener("pointerdown", event => {
      startedOutside = event.isPrimary && event.button === 0 && onBackdrop(event);
    });
    dialog.addEventListener("pointercancel", () => { startedOutside = false; });
    dialog.addEventListener("click", event => {
      if (startedOutside && onBackdrop(event)) dialog.close();
      startedOutside = false;
    });
  }
  dialog.addEventListener("close", () => {
    if (/^#(convert|fields|writer)-/.test(location.hash)) {
      history.replaceState(history.state, "", location.pathname + location.search);
    }
  });
  window.addEventListener("hashchange", locate);
  filter();
  compareProfiles();
  compare();
  locate();
})();
