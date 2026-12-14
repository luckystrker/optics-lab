"use strict";
(() => {
  const $ = (id) => document.getElementById(id);
  const ru = document.documentElement.lang === "ru";
  const t = (en, rus) => (ru ? rus : en);
  if (ru)
    document.querySelectorAll("[data-ru]").forEach((el) => {
      el.textContent = el.dataset.ru;
    });
  const put = (id, value) => {
    $(id).textContent = value;
  };
  const hide = (id, state) => {
    $(id).hidden = state;
  };
  const listen = (id, event, fn) => $(id).addEventListener(event, fn);
  const press = (element, state) => element.setAttribute("aria-pressed", state ? "true" : "false");
  const bound = (x, lo, hi) => Math.max(lo, Math.min(x, hi));
  const wrap = (x) => (x > 180 || x < -180 ? ((((x + 180) % 360) + 360) % 360) - 180 : x);
  const number = (x, n = 1) => (ru ? x.toFixed(n).replace(".", ",") : x.toFixed(n));
  const mm = (x) => number(x, 0) + t(" mm", " мм");
  const deg = (x) => number(x, Math.abs(x - Math.round(x)) < 0.05 ? 0 : 1) + "°";
  const pct = (x) => (x == null ? "—" : number(100 * x, 1) + "%");
  const fatal = (message) => {
    hide("error", false);
    put("error", message);
  };
  window.addEventListener("error", (event) => fatal(event.message));
  const { job, record, quadrature } = JSON.parse($("data").textContent);
  const canvas = $("optical"),
    ctx = canvas.getContext("2d", { alpha: false });
  const overlay = $("overlay"),
    pen = overlay.getContext("2d");
  document.title = job.title + " · Optics Lab";
  put("project", job.title);
  put("digest", "Optics Lab " + record.version + " · SHA-256 " + record.input_sha256);
  canvas.setAttribute(
    "aria-label",
    t(
      "Optical comparison. Arrow keys orbit, plus and minus zoom. Enter probes the center.",
      "Сравнение изображений. Стрелки вращают камеру, плюс и минус меняют масштаб. Enter измеряет центр.",
    ),
  );
  function check() {
    const test = Optics.solve(job, job.pose, quadrature);
    let largest = 0,
      failures = 0;
    function inspect(a, b) {
      if (typeof a === "number" && typeof b === "number") {
        largest = Math.max(largest, Math.abs(a - b));
        return Number.isFinite(a) && Math.abs(a - b) < 2e-8 * Math.max(1, Math.abs(b));
      }
      if (b && typeof b === "object") return Boolean(a) && Object.keys(b).every((k) => inspect(a[k], b[k]));
      return a === b;
    }
    const count = test.probes.length;
    test.probes.forEach((value, i) => {
      if (!inspect(value, record.result.probes[i])) failures++;
    });
    if (!inspect(test.eye_mm, record.result.eye_mm)) failures = count;
    $("led").className = failures ? "fail" : "ok";
    const text = t("Python check ", "Сверка с Python ") + (count - failures) + "/" + count;
    put("verified", text);
    $("audit").setAttribute("aria-label", text);
    put(
      "auditText",
      text +
        t(
          " · Initial pose only. Max. absolute numeric difference ",
          " · Только начальная поза. Наибольшее абсолютное расхождение чисел ",
        ) +
        largest.toExponential(2),
    );
    if (failures)
      fatal(
        t(
          "The embedded numerical control failed. Treat these frames as unverified.",
          "Часть контрольных точек не совпала. Достоверность кадра не подтверждена.",
        ),
      );
  }
  check();

  const initialMode = matchMedia("(max-width:630px)").matches ? "wipe" : "pair";
  let pose = { ...job.pose },
    mode = initialMode,
    tab = "camera",
    exposure = 0,
    head = 0;
  let playing = false,
    probe = null,
    lastFrame = null,
    split = 0.5;
  let dirty = false,
    revision = 0,
    request = 0,
    frame = null;
  let idleTimer,
    tickPending = false,
    lastTime = 0,
    qualityDue = true,
    drag = null;
  let previousMotion = 0,
    previousFps = 0,
    previewWidth = 168;
  const half = job.side_mm / 2;
  const ranges = [
    "azimuth_deg",
    "elevation_deg",
    "rotation_deg",
    "distance_mm",
    "field_mm",
    "pupil_mm",
    "focus_dpt",
    "window_fraction",
    "backdrop",
    "slide_mm",
  ];
  const choices = (id, items) => {
    $(id).replaceChildren(...items.map(([v, label]) => new Option(label, String(v))));
  };
  const presets = Array.from($("presets").querySelectorAll("button"));
  const headWidth = job.head_separation_mm / 2,
    ipd = job.ipd_mm / 2;
  const heads = [
    [0, t("Center", "Центр")],
    [-headWidth, t("Viewer 1", "Зритель 1")],
    [headWidth, t("Viewer 2", "Зритель 2")],
  ];
  const eyes = [[0, t("Center ray origin", "По центру")]];
  for (const [x, name] of heads) {
    eyes.push([x - ipd, name + t(" · left", " · левый")], [x + ipd, name + t(" · right", " · правый")]);
  }
  if (!eyes.some(([x]) => x === pose.eye_offset_mm))
    eyes.push([pose.eye_offset_mm, mm(pose.eye_offset_mm)]);
  choices("eye_offset_mm", eyes);
  choices("head", heads);
  const specs = [...new Set(job.specimens.map((s) => s.name))].map((s, i) => [i, s]);
  choices("object", specs);
  if (job.panel) {
    choices(
      "block_index",
      job.panel.blocks.map((k, i) => [
        i,
        job.panel.active_pixels.map((x) => x / k).join(" × ") +
          t(" lenses · ", " линз · ") +
          k +
          " × " +
          k +
          t(" px", " пкс"),
      ]),
    );
    hide("panelMethod", false);
  } else {
    for (const key of ["panel", "lenslet"])
      $("model")
        .querySelector('[value="' + key + '"]')
        .remove();
  }
  const useList = specs.length > 3 || specs.some((x) => x[1].length > 12);
  hide("objectSelect", !useList);
  hide("sceneNames", useList || specs.length === 1);
  specs.forEach(([i, title]) => {
    const button = document.createElement("button");
    button.textContent = title;
    button.addEventListener("click", () => chooseObject(i));
    $("sceneNames").append(button);
  });
  const minDistance = Math.max(1.74 * half + 6, Math.min(job.side_mm * 1.6, job.pose.distance_mm));
  $("distance_mm").min = Math.min(minDistance, job.pose.distance_mm);
  $("distance_mm").max = Math.max(job.pose.distance_mm * 2, job.side_mm * 15);
  $("field_mm").min = Math.min(job.side_mm * 0.25, job.pose.field_mm);
  $("field_mm").max = Math.max(job.side_mm * 3, job.pose.field_mm);
  $("slide_mm").max = Math.max(job.side_mm, Math.abs(pose.slide_mm));
  $("slide_mm").min = -Number($("slide_mm").max);
  hide("supportLabel", !job.support);
  if (job.support) put("supportName", job.support.name);
  hide("stopLabel", !job.blocker_front && !job.blocker_back);
  for (const key of ["front", "back"])
    if (!job["blocker_" + key])
      $("blocker")
        .querySelector('[value="' + key + '"]')
        .remove();

  function outputs() {
    put("sizeOut", mm(job.side_mm * pose.scale));
    put("fOut", "f/" + number(pose.f_number, 1));
    put("azimuthOut", deg(pose.azimuth_deg));
    put("elevationOut", deg(pose.elevation_deg));
    put("rotationOut", deg(pose.rotation_deg));
    put("distanceOut", mm(pose.distance_mm));
    put("fieldOut", mm(pose.field_mm));
    put("pupilOut", number(pose.pupil_mm, 1) + t(" mm", " мм"));
    put(
      "windowOut",
      job.window_mm.map((x) => number(x * pose.window_fraction, 1)).join(" × ") + t(" mm", " мм"),
    );
    put("bgOut", number(pose.backdrop, 3));
    put("slideOut", mm(pose.slide_mm));
    put("focusOut", number(pose.focus_dpt ?? 1000 / pose.distance_mm, 2) + t(" D", " дптр"));
    put("exposureOut", number(exposure, 2) + " EV");
    put("angles", t("AZ ", "Аз ") + deg(pose.azimuth_deg) + t("  EL ", "  Эл ") + deg(pose.elevation_deg));
    for (const el of presets) {
      const [a, e] = el.dataset.view.split(",").map(Number);
      press(
        el,
        pose.elevation_deg === e && (Math.abs(e) === 90 || Math.abs(wrap(pose.azimuth_deg - a)) < 1e-8),
      );
    }
  }
  function sync() {
    pose.azimuth_deg = wrap(pose.azimuth_deg);
    pose.rotation_deg = wrap(pose.rotation_deg);
    for (const id of ranges) $(id).value = pose[id] ?? 1000 / pose.distance_mm;
    const spec = job.specimens[pose.specimen],
      src = spec.emitters[pose.emitter];
    const array = pose.model === "lenslet",
      onPanel = array || pose.model === "panel";
    $("scaleFactor").value = pose.scale;
    $("block_index").value = pose.block_index;
    $("f_number").value = pose.f_number;
    hide("blocks", !array);
    hide("focal", !array);
    hide("panelPresets", !onPanel);
    const active = specs.findIndex(([, name]) => name === spec.name);
    for (const [i, el] of [...$("sceneNames").children].entries()) press(el, i === active);
    $("object").value = active;
    hide("lampLabel", !job.specimens.some((s) => s.name === spec.name && s.lighting !== spec.lighting));
    $("lit").checked = spec.lighting === "directional";
    choices(
      "emitter",
      spec.emitters.map((item, i) => [i, item.name]),
    );
    for (const id of ["model", "emitter", "samples", "blocker", "eye_offset_mm"]) $(id).value = pose[id];
    for (const id of ["support", "stripes"]) $(id).checked = pose[id];
    $("head").value = head;
    $("exposure").value = exposure;
    $("autoFocus").checked = pose.focus_dpt === null;
    $("focus_dpt").disabled = pose.focus_dpt === null || !pose.pupil_mm || pose.samples === 1;
    $("autoFocus").disabled = pose.samples === 1 || !pose.pupil_mm;
    $("samples").disabled = !pose.pupil_mm;
    hide("shiftLabel", pose.blocker === "off");
    hide("sources", pose.model !== "volume");
    hide("opening", pose.model !== "window");
    const notes = {
      volume: t(
        "Fixed isotropic emitters. Creating this field in matter is an assumption.",
        "Источники светят во все стороны. Возможность создать такое свечение в воздухе пока не подтверждена.",
      ),
      panel: t(
        "A flat image from above stays on the panel. No angle control.",
        "Плоский вид сверху остаётся на поверхности панели. Виды для глаз не разделяются.",
      ),
      lenslet:
        t(
          "Ideal thin lenses. Look from above. Cone per axis near the normal ",
          "Идеальные тонкие линзы. Смотреть сверху. Углы от нормали по каждой оси ",
        ) +
        "±" +
        deg((Math.atan(0.5 / pose.f_number) * 180) / Math.PI) +
        ".",
      window: t(
        "Optimistic limit for straight rays through the opening. No diffraction or brightness loss.",
        "Прямые лучи через окно при идеальном управлении. Дифракция и потери яркости не учтены.",
      ),
      ideal: t(
        "All required rays are assumed available. The backdrop remains visible.",
        "Допускаем любые нужные лучи. Фон продолжает просвечивать.",
      ),
      off: t(
        "Only physical objects and the environment. No modeled image signal.",
        "Остаются физические предметы и фон. Сигнал изображения равен нулю.",
      ),
    };
    put("scope", notes[pose.model]);
    const srcInfo =
      src.kind === "grid"
        ? src.cells +
          "³ · " +
          number((job.side_mm * pose.scale) / src.cells, 2) +
          t(" mm/cell", " мм/ячейка")
        : t("Layers ", "Слоёв ") + src.radii_mm.length;
    const plate = onPanel
      ? job.panel.active_pixels.join(" × ") +
        " · " +
        job.panel.active_pixels.map((n) => number(job.panel.pixel_pitch_mm * n, 2)).join(" × ") +
        t(" mm", " мм")
      : "";
    put(
      "gridInfo",
      spec.name +
        " · " +
        t("Cube ", "Куб ") +
        mm(job.side_mm * pose.scale) +
        (pose.model === "volume" ? " · " + srcInfo : onPanel ? " · " + plate : ""),
    );
    for (const button of $("mode").children) press(button, button.dataset.mode === mode);
    for (const button of $("controls").children) {
      press(button, button.dataset.tab === tab);
      hide(button.dataset.tab, button.dataset.tab !== tab);
    }
    hide("viewpoint", mode === "stereo");
    hide("stereoPair", mode !== "stereo");
    $("stage").dataset.layout = mode;
    hide("wipe", mode !== "wipe");
    hide("handle", mode !== "wipe");
    $("split").value = split * 100;
    $("handle").style.left = split * 100 + "%";
    press($("play"), playing);
    put(
      "playLabel",
      playing
        ? t("Pause", "Пауза")
        : $("motion").value === "camera"
          ? t("Orbit", "Облёт")
          : t("Rotate", "Поворот"),
    );
    $("playShape").setAttribute("d", playing ? "M4 3h4v14H4ZM12 3h4v14h-4Z" : "M5 3l12 7-12 7Z");
    outputs();
  }

  const srgb = Uint8ClampedArray.from({ length: 65536 }, (_, i) => {
    const x = i / 65535;
    return 255 * (x <= 0.0031308 ? 12.92 * x : 1.055 * x ** (1 / 2.4) - 0.055);
  });
  const paired = (layout) => layout === "pair" || layout === "stereo";
  function display(f) {
    if (!f) return;
    const { n, images, layout, stats, poses } = f;
    const dual = paired(layout);
    const w = dual ? n * 2 : n;
    if (canvas.width !== w || canvas.height !== n) {
      canvas.width = w;
      canvas.height = n;
    }
    const image = ctx.createImageData(w, n),
      dest = image.data,
      scale = 65535 * 2 ** exposure;
    for (let i = 0, z = 0; i < n; i++)
      for (let j = 0; j < w; j++) {
        const col = j % n,
          off = 6 * (i * n + col);
        const data = images[layout === "stereo" && j >= n ? 1 : 0];
        const isRef = layout === "wipe" ? col < n * split : layout === "pair" && j < n;
        for (let k = 0; k < 3; k++) {
          const value =
            layout === "delta"
              ? Math.abs(data[off + k] - data[off + 3 + k])
              : data[off + (isRef ? 0 : 3) + k];
          dest[z++] = srgb[Math.min(65535, Math.max(0, Math.round(value * scale)))];
        }
        dest[z++] = 255;
      }
    ctx.putImageData(image, 0, 0);
    const [energy, sse, visible, direct, outside, total] = stats;
    put("errorValue", pct(energy > 0 ? Math.sqrt(sse / energy) : null));
    put("leakValue", pct(total > 0 ? outside / total : null));
    put("reachValue", pct(visible > 0 ? direct / visible : null));
    const s = poses[0],
      spec = job.specimens[s.specimen];
    const label = {
      volume: t("Volume", "Объём"),
      window: t("Window", "Окно"),
      ideal: t("Ideal", "Идеал"),
      panel: t("Panel", "Панель"),
      lenslet: t("Lenses", "Линзы"),
      off: t("Off", "Выкл."),
    }[s.model];
    put(
      "tagA",
      layout === "delta"
        ? t("Absolute RGB difference", "Разность по модулю")
        : layout === "stereo"
          ? t("Left eye", "Левый глаз")
          : t("Reference", "Эталон"),
    );
    hide("tagB", layout === "delta");
    put("tagB", layout === "stereo" ? t("Right eye", "Правый глаз") : t("Model", "Расчёт") + " · " + label);
    canvas.title = spec.name + " · " + label;
    annotations();
  }

  function annotations() {
    const f = lastFrame;
    if (!f) return;
    const box = canvas.getBoundingClientRect(),
      ratio = Math.min(3, window.devicePixelRatio || 1);
    overlay.width = Math.round(box.width * ratio);
    overlay.height = Math.round(box.height * ratio);
    pen.setTransform(ratio, 0, 0, ratio, 0, 0);
    const width = box.width / (paired(f.layout) ? 2 : 1);
    const raw = f.poses[0].field_mm * (width < 260 ? 0.13 : 0.16);
    const base = 10 ** Math.floor(Math.log10(raw));
    const length = [1, 2, 5, 10]
      .map((v) => v * base)
      .reduce((a, b) => (Math.abs(a - raw) < Math.abs(b - raw) ? a : b));
    $("scale").style.width = (length / f.poses[0].field_mm) * width + "px";
    put("scaleText", length >= 1 ? mm(length) : number(length, 3) + t(" mm", " мм"));
    for (let eye = 0; eye < (paired(f.layout) ? 2 : 1); eye++) {
      pen.save();
      pen.translate(eye * width, 0);
      pen.beginPath();
      pen.rect(0, 0, width, box.height);
      pen.clip();
      const p = f.poses[f.layout === "stereo" ? eye : 0];
      if ($("bounds").checked) {
        const scene = Optics.prepare(job, p, quadrature);
        const point = (x, y, z, rotate) => {
          const pix = Optics.project(
            scene,
            rotate ? [x * scene.cc - y * scene.ss, x * scene.ss + y * scene.cc, z] : [x, y, z],
          );
          return pix ? [pix[0] * width, pix[1] * box.height] : null;
        };
        function line(a, b) {
          if (a && b) {
            pen.moveTo(...a);
            pen.lineTo(...b);
          }
        }
        const nodes = [],
          radius = half * p.scale;
        for (let i = 0; i < 8; i++)
          nodes.push(
            point(
              i & 1 ? radius : -radius,
              i & 2 ? radius : -radius,
              scene.center[2] + (i & 4 ? radius : -radius),
              true,
            ),
          );
        pen.lineWidth = 1;
        pen.strokeStyle = "rgba(193,219,238,.5)";
        pen.setLineDash([4, 5]);
        pen.beginPath();
        for (let i = 0; i < 8; i++) for (const j of [1, 2, 4]) if (!(i & j)) line(nodes[i], nodes[i + j]);
        pen.stroke();
        pen.setLineDash([]);
        if (p.model === "window" || scene.panel) {
          const [a, b] = scene.w;
          const corners = [
            [-a, -b],
            [a, -b],
            [a, b],
            [-a, b],
          ].map(([x, y]) => point(x, y, 0, false));
          pen.strokeStyle = "#88e1d8";
          pen.beginPath();
          for (let j = 0; j < 4; j++) line(corners[j], corners[(j + 1) % 4]);
          pen.stroke();
        }
      }
      if (probe) {
        const x = (probe.u + 0.5) * width,
          y = (0.5 - probe.v) * box.height;
        pen.beginPath();
        pen.arc(x, y, 6, 0, 2 * Math.PI);
        for (const z of [-1, 1]) {
          pen.moveTo(x + z * 4, y);
          pen.lineTo(x + z * 11, y);
          pen.moveTo(x, y + z * 4);
          pen.lineTo(x, y + z * 11);
        }
        pen.strokeStyle = "#001418bb";
        pen.lineWidth = 3.5;
        pen.stroke();
        pen.strokeStyle = "#cafff9";
        pen.lineWidth = 1.5;
        pen.stroke();
      }
      pen.restore();
    }
  }

  function selectedPose() {
    if (mode !== "stereo") return { ...pose };
    return { ...pose, eye_offset_mm: head + (probe && probe.eye === 1 ? ipd : -ipd) };
  }
  function chart(id) {
    const node = $(id),
      width = node.clientWidth,
      height = node.clientHeight;
    const c = node.getContext("2d"),
      dpr = Math.min(3, window.devicePixelRatio || 1);
    node.width = Math.round(width * dpr);
    node.height = Math.round(height * dpr);
    c.scale(dpr, dpr);
    c.font = "11px system-ui, sans-serif";
    c.textBaseline = "middle";
    c.fillStyle = "#0d1216";
    c.fillRect(0, 0, width, height);
    return { c, width, height };
  }
  function rayChart(scene) {
    const { chief, segments, behind, distance, aperture, miss, feedBlocked } = Optics.path(
      scene,
      probe.u,
      probe.v,
    );
    const { c, width: w, height: h } = chart("profile");
    const x0 = 10,
      x1 = w - 10,
      y0 = 29,
      y1 = h - 26;
    const middle = Math.hypot(...scene.origin.map((x, k) => x - scene.center[k]));
    const span = job.side_mm * scene.p.scale * 1.05,
      low = Math.max(0, middle - span),
      high = middle + span;
    const x = (t) => x0 + ((x1 - x0) * (t - low)) / (high - low);
    const physical = chief.physical_mm,
      target = chief.reference_mm;
    const stroke = (z, color) => {
      if (z === null || z < low || z > high) return;
      c.strokeStyle = color;
      c.beginPath();
      c.moveTo(x(z), y0 - 5);
      c.lineTo(x(z), y1);
      c.stroke();
    };
    c.fillStyle = "#a5b3bb";
    const ticks = w < 350 ? 2 : 4;
    for (let i = 0; i <= ticks; i++) {
      const t = low + ((high - low) * i) / ticks;
      c.textAlign = i === 0 ? "left" : i === ticks ? "right" : "center";
      c.fillText(mm(t), x(t), h - 12);
      stroke(t, "#253138");
    }
    if (physical !== null && physical < high) {
      c.fillStyle = "#8399aa33";
      c.fillRect(x(Math.max(physical, low)), y0, x1 - x(Math.max(physical, low)), y1 - y0);
    }
    const density = (s) => s.rgb[0] + s.rgb[1] + s.rgb[2];
    let peak = 0;
    for (const segment of segments) peak = Math.max(peak, density(segment));
    c.save();
    c.beginPath();
    c.rect(x0, y0, x1 - x0, y1 - y0);
    c.clip();
    for (const segment of segments) {
      if (!density(segment)) continue;
      const scale = 1 / Math.max(...segment.rgb);
      c.fillStyle =
        "rgb(" +
        segment.rgb.map((v) => srgb[bound(Math.round(v * scale * 50000), 0, 65535)]).join(",") +
        ")";
      const top = y1 - (density(segment) / peak) * (y1 - y0);
      c.fillRect(x(segment.near), top, x(segment.far) - x(segment.near), y1 - top);
    }
    c.restore();
    c.textAlign = "left";
    c.fillStyle = "#aebfc8";
    if (scene.p.model === "volume")
      c.fillText(t("Peak ", "Пик ") + number(peak, 4) + t(" /mm", " /мм"), x0, 12);
    else if (scene.p.model === "window" || scene.panel) stroke(distance, "#88e1d8");
    stroke(physical, "#d1dce4");
    if (target !== null) {
      stroke(target, "#ffbf6b");
      c.fillStyle = "#ffbf6b";
      c.textAlign = "right";
      c.fillText(t("Surface ", "Поверхность ") + mm(target), x1, 12);
    }
    c.fillStyle = "#536571";
    c.fillRect(x0, y1, x1 - x0, 1);
    let explanation = t("No distributed source in this mode.", "В этом режиме объёмных источников нет.");
    if (scene.p.model === "volume")
      explanation =
        behind === null
          ? peak
            ? t("Light without a visible reference surface.", "Свет без видимой поверхности эталона.")
            : t("No light from the volume on this ray.", "По этому лучу в глаз не попал свет из объёма.")
          : pct(behind) +
            t(
              " of the signal originates behind the first surface.",
              " сигнала приходит из-за первой поверхности эталона.",
            );
    put("contribution", explanation);
    $("profile").setAttribute("aria-label", explanation);
    const view = chart("footprint"),
      b = view.c,
      cx = view.width / 2,
      cy = view.height / 2;
    const [a, d] = scene.w;
    const r = Math.max(...job.window_mm) * 0.5;
    const extent = aperture
      ? Math.min(r * 3, Math.max(r, Math.abs(aperture[0]), Math.abs(aperture[1])))
      : r;
    const scale = (Math.min(view.width, view.height) - 28) / (2 * extent);
    b.strokeStyle = "#52646f";
    b.lineWidth = 1;
    b.beginPath();
    b.moveTo(cx, 6);
    b.lineTo(cx, view.height - 6);
    b.moveTo(6, cy);
    b.lineTo(view.width - 6, cy);
    b.stroke();
    b.fillStyle = "#aebfc8";
    b.textAlign = "right";
    b.fillText("+X", view.width - 8, cy - 10);
    b.textAlign = "left";
    b.fillText("+Y", cx + 7, 10);
    b.fillStyle = "#88e1d822";
    b.strokeStyle = "#88e1d8";
    b.fillRect(cx - a * scale, cy - d * scale, 2 * a * scale, 2 * d * scale);
    b.strokeRect(cx - a * scale, cy - d * scale, 2 * a * scale, 2 * d * scale);
    let status;
    if (!aperture)
      status =
        target === null
          ? t("No reference hit.", "Луч проходит мимо эталона.")
          : t("The continuation points away from the window.", "Продолжение луча не идёт к окну.");
    else {
      const dx = aperture[0],
        dy = -aperture[1],
        far = Math.max(Math.abs(dx), Math.abs(dy)) > extent;
      const k = scale * Math.min(1, extent / Math.max(1e-14, Math.abs(dx), Math.abs(dy)));
      b.strokeStyle = b.fillStyle = chief.direct ? "#8af5df" : "#ffbf6b";
      b.beginPath();
      b.moveTo(cx, cy);
      b.lineTo(cx + k * dx, cy + k * dy);
      b.stroke();
      b.beginPath();
      b.arc(cx + k * dx, cy + k * dy, 4.5, 0, Math.PI * 2);
      if (far) b.stroke();
      else b.fill();
      status = chief.direct
        ? t("Inside the aperture.", "Луч внутри окна.")
        : !chief.visible
          ? t("Front view obstructed.", "Обзор перекрыт.")
          : !scene.w[0]
            ? t("Window closed.", "Окно закрыто.")
            : miss > 0
              ? t("Outside by ", "За краем на ") + number(miss, 1) + t(" mm.", " мм.")
              : feedBlocked
                ? t("Feed path blocked.", "Путь от окна перекрыт.")
                : t("Boundary.", "На границе.");
      if (far) status += t(" Beyond plot.", " Точка вне графика.");
    }
    put("intercept", status);
    $("footprint").setAttribute("aria-label", status);
  }

  function inspect() {
    hide("probe", !probe);
    if (!probe || !lastFrame) return;
    const p = lastFrame.config[lastFrame.layout === "stereo" ? probe.eye : 0];
    const scene = Optics.prepare(job, p, quadrature);
    const value = Optics.probe(scene, probe.u, probe.v),
      c = value.chief;
    rayChart(scene);
    const distance = (x) => number(x, 1) + t(" mm", " мм");
    const physical = c.physical ? c.physical + " · " + distance(c.physical_mm) : t("Background", "Фон");
    const reference = c.reference
      ? c.reference + " · " + distance(c.reference_mm)
      : t("Miss", "Мимо модели");
    put(
      "probeTitle",
      (lastFrame.layout === "stereo"
        ? (probe.eye ? t("Right", "Правый") : t("Left", "Левый")) + " · "
        : "") +
        (c.visible ? reference : physical) +
        (c.reference && !c.visible ? t(" · occluded", " · перекрыто") : ""),
    );
    $("probeData").replaceChildren();
    for (const [text, x] of [
      [t("Reference RGB", "Эталон RGB"), value.reference],
      [t("Model RGB", "Расчёт RGB"), value.candidate],
      [t("Signal alone", "Только источник"), value.signal],
    ]) {
      const div = document.createElement("div"),
        key = document.createElement("span"),
        data = document.createElement("code");
      key.textContent = text;
      data.textContent = x.map((v) => number(v, 4)).join("  ");
      div.append(key, data);
      $("probeData").append(div);
    }
    put(
      "detail",
      t("Pupil hits ", "Попадания по зрачку ") +
        pct(value.visible) +
        t(" · Direct ", " · Через окно ") +
        pct(value.direct) +
        t(" · Physical scene ", " · Реальная сцена ") +
        physical,
    );
  }

  // At most one outstanding tile per worker. Motion can preempt an expensive
  // pupil refinement without presenting mixed angles or stale scan lines.
  const pool = [];
  let fallback = false;
  function localFallback() {
    if (fallback) return;
    fallback = true;
    for (const entry of pool) entry.worker.terminate();
    pool.length = 0;
    pool.push({ busy: false });
    frame = null;
    dirty = true;
    queue();
  }
  function allocate() {
    try {
      const code = $("kernel").textContent + "\n" + $("worker").textContent;
      const url = URL.createObjectURL(new Blob([code], { type: "text/javascript" }));
      const count = bound((navigator.hardwareConcurrency || 4) - 1, 1, 6);
      for (let i = 0; i < count; i++) {
        const worker = new Worker(url);
        const entry = { worker, busy: false };
        pool.push(entry);
        worker.onmessage = (event) => receive(entry, event.data);
        worker.onerror = (event) => {
          event.preventDefault();
          localFallback();
        };
        worker.postMessage({ job: workerJob, quadrature });
      }
      URL.revokeObjectURL(url);
    } catch {
      localFallback();
    }
  }
  function produce(entry) {
    if (!frame || entry.busy || frame.cursor >= frame.tasks.length) return;
    const f = frame,
      task = f.tasks[f.cursor++];
    entry.busy = true;
    if (entry.worker) {
      entry.worker.postMessage(task);
    } else {
      setTimeout(() => {
        if (frame !== f) {
          entry.busy = false;
          produce(entry);
          return;
        }
        const { request, eye, pose, n, first, last, aa } = task;
        const scene = Optics.prepare(job, pose, quadrature);
        receive(entry, { request, eye, first, ...Optics.render(scene, n, first, last, aa) });
      }, 0);
    }
  }
  function receive(entry, data) {
    entry.busy = false;
    const f = frame;
    if (f && data.request === f.request) {
      f.images[data.eye].set(data.pixels, 6 * data.first * f.n);
      for (let k = 0; k < 6; k++) f.stats[k] += data.stats[k];
      f.done++;
      if (f.fine) $("progress").value = f.done / f.tasks.length;
      if (f.done === f.tasks.length) {
        frame = null;
        if (f.layout === mode && (f.revision === revision || !f.fine)) finish(f);
        queue();
      }
    }
    produce(entry);
  }

  function finish(f) {
    lastFrame = f;
    display(f);
    inspect();
    const now = performance.now(),
      elapsed = now - f.began;
    const spp = (f.poses[0].pupil_mm > 0 ? f.poses[0].samples : 1) * f.aa * f.aa;
    let text = f.n + "² · " + spp + t(" spp", " отсч./пкс");
    if (!f.fine) {
      const dt = now - previousMotion;
      if (previousMotion && dt < 200) previousFps = 0.8 * (previousFps || 1000 / dt) + (0.2 * 1000) / dt;
      else previousFps = 0;
      previousMotion = now;
      const ratio = bound(Math.sqrt(29 / Math.max(elapsed, 1)), 0.8, 1.08);
      previewWidth = bound(Math.round((f.n * ratio) / 8) * 8, 96, 336);
      text =
        t("Preview · ", "Эскиз · ") +
        f.n +
        "²" +
        (previousFps ? " · " + Math.round(previousFps) + " fps" : "");
    } else {
      previousMotion = 0;
      text += " · " + Math.round(elapsed) + t(" ms", " мс");
    }
    $("progress").classList.remove("busy");
    put("live", text);
    $("live").dataset.phase = f.fine ? "settled" : "motion";
    canvas.dataset.generation = f.request;
  }

  function start(fine) {
    const config =
      mode === "stereo" ? [-ipd, ipd].map((x) => ({ ...pose, eye_offset_mm: head + x })) : [{ ...pose }];
    const poses = config.map((p) => (fine ? p : { ...p, samples: 1 }));
    const aa = fine && $("aa").checked ? 2 : 1;
    const spp = (poses[0].pupil_mm ? poses[0].samples : 1) * aa * aa;
    // Keep pixel scale independent of the number of views in the metrics.
    const n = fine ? Math.round(bound($("frames").clientHeight * 1.25, 288, 512) / 8) * 8 : previewWidth;
    const stride = fine
      ? bound(Math.floor((fallback ? 4500 : 14500) / (n * spp)), 1, 28)
      : Math.ceil(n / (pool.length * (fallback ? 8 : 2)));
    const tasks = [];
    request++;
    for (let first = 0; first < n; first += stride)
      for (let eye = 0; eye < poses.length; eye++)
        tasks.push({ request, eye, pose: poses[eye], n, first, last: Math.min(first + stride, n), aa });
    frame = {
      request,
      n,
      config,
      poses,
      revision,
      layout: mode,
      aa,
      fine,
      cursor: 0,
      done: 0,
      tasks,
      stats: [0, 0, 0, 0, 0, 0],
      images: poses.map(() => new Float32Array(6 * n * n)),
      began: performance.now(),
    };
    if (fine) {
      previousMotion = 0;
      put("live", t("Refining", "Уточнение") + " · " + n + "² · " + spp + t(" spp", " отсч./пкс"));
      $("live").dataset.phase = "refining";
      $("progress").value = 0;
      $("progress").classList.add("busy");
    }
    pool.forEach(produce);
  }

  function queue() {
    if (!tickPending) {
      tickPending = true;
      requestAnimationFrame(tick);
    }
  }
  function tick(now) {
    tickPending = false;
    if (playing) {
      if (!frame) {
        const key = $("motion").value === "camera" ? "azimuth_deg" : "rotation_deg";
        pose[key] = wrap(pose[key] + (lastTime ? Math.min(120, now - lastTime) : 0) * 0.023);
        lastTime = now;
        $(key).value = pose[key];
        revision++;
        dirty = true;
        outputs();
      }
    }
    if (!frame && dirty) {
      dirty = false;
      start(false);
    } else if (!frame && qualityDue && !playing && !drag) {
      qualityDue = false;
      start(true);
    }
  }
  function changed() {
    revision++;
    dirty = true;
    qualityDue = false;
    clearTimeout(idleTimer);
    $("progress").classList.remove("busy");
    if (frame && (frame.fine || frame.layout !== mode)) frame = null;
    if (!playing)
      idleTimer = setTimeout(() => {
        qualityDue = true;
        queue();
      }, 150);
    queue();
  }
  function pause() {
    if (playing) {
      playing = false;
      lastTime = 0;
      sync();
      changed();
    }
  }
  function play() {
    playing = !playing;
    lastTime = 0;
    sync();
    changed();
  }
  function chooseObject(i, lighting = job.specimens[pose.specimen].lighting) {
    const name = specs[i][1],
      same = job.specimens[pose.specimen].name === name;
    let j = job.specimens.findIndex((s) => s.name === name && s.lighting === lighting);
    if (j < 0) j = job.specimens.findIndex((s) => s.name === name);
    pose.specimen = j;
    if (!same || pose.emitter >= job.specimens[j].emitters.length) pose.emitter = 0;
    if (!same) {
      probe = null;
      hide("probe", true);
    }
    sync();
    changed();
  }
  function reset() {
    playing = false;
    lastTime = 0;
    probe = null;
    head = 0;
    split = 0.5;
    exposure = 0;
    pose = { ...job.pose };
    mode = initialMode;
    tab = "camera";
    $("bounds").checked = false;
    $("aa").checked = false;
    $("motion").value = "camera";
    hide("probe", true);
    sync();
    changed();
  }
  function orient(a, e) {
    pose.azimuth_deg = wrap(a);
    pose.elevation_deg = bound(e, -90, 90);
    $("azimuth_deg").value = pose.azimuth_deg;
    $("elevation_deg").value = pose.elevation_deg;
    outputs();
    changed();
  }
  function zoom(field) {
    const slider = $("field_mm");
    pose.field_mm = bound(field, +slider.min, +slider.max);
    slider.value = pose.field_mm;
    outputs();
    changed();
  }
  listen("object", "change", (e) => chooseObject(+e.target.value));
  for (const id of ["block_index", "f_number", "scaleFactor"])
    listen(id, "input", () => {
      pose[id === "scaleFactor" ? "scale" : id] = +$(id).value;
      sync();
      changed();
    });
  for (const id of ["mini", "full"])
    listen(id, "click", () => {
      pause();
      pose.scale = id === "mini" ? 0.15 : 1;
      pose.field_mm = job.side_mm * (id === "mini" ? 0.72 : 1.55);
      pose.azimuth_deg = 0;
      pose.elevation_deg = 90;
      sync();
      changed();
    });
  listen("lit", "change", () =>
    chooseObject(+$("object").value, $("lit").checked ? "directional" : "prescribed"),
  );
  for (const id of ranges)
    listen(id, "input", () => {
      if (id === "azimuth_deg" || id === "rotation_deg") pause();
      pose[id] = +$(id).value;
      if (id === "distance_mm" && pose.focus_dpt === null) $("focus_dpt").value = 1000 / pose.distance_mm;
      if (id === "pupil_mm") sync();
      outputs();
      changed();
    });
  for (const id of ["model", "blocker", "emitter", "samples", "eye_offset_mm"])
    listen(id, "change", () => {
      pose[id] = id === "model" || id === "blocker" ? $(id).value : +$(id).value;
      sync();
      changed();
    });
  listen("head", "change", () => {
    head = +$("head").value;
    changed();
  });
  listen("autoFocus", "change", () => {
    pose.focus_dpt = $("autoFocus").checked ? null : bound(1000 / pose.distance_mm, 0, 12);
    sync();
    changed();
  });
  for (const id of ["support", "stripes"])
    listen(id, "change", () => {
      pose[id] = $(id).checked;
      if (id === "stripes" && pose.stripes && !pose.backdrop) pose.backdrop = 0.18;
      sync();
      changed();
    });
  listen("motion", "change", () => {
    lastTime = 0;
    sync();
  });
  listen("aa", "change", changed);
  listen("bounds", "change", annotations);
  listen("exposure", "input", () => {
    exposure = +$("exposure").value;
    outputs();
    display(lastFrame);
  });
  function divider(fraction) {
    split = bound(fraction, 0, 1);
    $("split").value = 100 * split;
    $("handle").style.left = 100 * split + "%";
    display(lastFrame);
  }
  listen("split", "input", () => divider(+$("split").value / 100));
  for (const button of $("mode").children)
    button.addEventListener("click", () => {
      const old = mode;
      mode = button.dataset.mode;
      if (old === "stereo" && mode !== "stereo") probe = null;
      if (old !== "stereo" && mode === "stereo") {
        head = heads.reduce((a, b) =>
          Math.abs(a[0] - pose.eye_offset_mm) <= Math.abs(b[0] - pose.eye_offset_mm) ? a : b,
        )[0];
      }
      sync();
      changed();
    });
  for (const button of $("controls").children)
    button.addEventListener("click", () => {
      tab = button.dataset.tab;
      sync();
    });
  for (const button of presets)
    button.addEventListener("click", () => {
      pause();
      orient(...button.dataset.view.split(",").map(Number));
    });
  listen("play", "click", play);
  listen("reset", "click", reset);
  listen("clear", "click", () => {
    probe = null;
    inspect();
    annotations();
  });
  listen("optical", "wheel", (event) => {
    event.preventDefault();
    zoom(
      pose.field_mm * Math.exp(bound(event.deltaY * (event.deltaMode === 1 ? 0.03 : 0.0015), -0.3, 0.3)),
    );
  });
  const pointers = new Map();
  const gap = () => {
    const [a, b] = [...pointers.values()];
    return Math.hypot(a.x - b.x, a.y - b.y);
  };
  listen("optical", "pointerdown", (event) => {
    if (event.button !== 0) return;
    pause();
    canvas.setPointerCapture(event.pointerId);
    pointers.set(event.pointerId, { x: event.clientX, y: event.clientY });
    if (pointers.size === 2) {
      drag = { type: "zoom", distance: Math.max(gap(), 1), field: pose.field_mm };
      return;
    }
    const box = canvas.getBoundingClientRect();
    const wipe = mode === "wipe" && Math.abs(event.clientX - box.left - box.width * split) < 18;
    drag = {
      type: wipe ? "wipe" : "orbit",
      x: event.clientX,
      y: event.clientY,
      a: pose.azimuth_deg,
      e: pose.elevation_deg,
      box,
      moved: false,
    };
    canvas.classList.add("drag");
  });
  listen("optical", "pointermove", (event) => {
    if (!drag || !pointers.has(event.pointerId)) return;
    pointers.set(event.pointerId, { x: event.clientX, y: event.clientY });
    if (drag.type === "zoom") {
      if (pointers.size === 2) zoom((drag.field * drag.distance) / Math.max(1, gap()));
      return;
    }
    const dx = event.clientX - drag.x,
      dy = event.clientY - drag.y;
    if (Math.hypot(dx, dy) > 3) drag.moved = true;
    if (drag.type === "wipe") divider((event.clientX - drag.box.left) / drag.box.width);
    else if (drag.moved)
      orient(drag.a - (dx * 185) / drag.box.height, drag.e + (dy * 145) / drag.box.height);
  });
  function drop(event) {
    pointers.delete(event.pointerId);
    if (!drag || pointers.size) return;
    const state = drag;
    drag = null;
    canvas.classList.remove("drag");
    if (event.type === "pointerup" && state.type === "orbit" && !state.moved) {
      const x = bound((event.clientX - state.box.left) / state.box.width, 0, 1) * (paired(mode) ? 2 : 1);
      const eye = x >= 1 && paired(mode) ? 1 : 0;
      probe = {
        u: bound(x - eye - 0.5, -0.5, 0.5),
        v: bound(0.5 - (event.clientY - state.box.top) / state.box.height, -0.5, 0.5),
        eye: mode === "stereo" ? eye : 0,
      };
      inspect();
      annotations();
    }
    queue();
  }
  for (const name of ["pointerup", "pointercancel", "lostpointercapture"]) listen("optical", name, drop);
  listen("optical", "keydown", (event) => {
    const a = pose.azimuth_deg,
      e = pose.elevation_deg;
    const fn = {
      ArrowLeft: () => orient(a - 5, e),
      ArrowRight: () => orient(a + 5, e),
      ArrowUp: () => orient(a, e + 5),
      ArrowDown: () => orient(a, e - 5),
      "+": () => zoom(pose.field_mm * 0.9),
      "=": () => zoom(pose.field_mm * 0.9),
      "-": () => zoom(pose.field_mm * 1.1),
      Home: reset,
      " ": play,
      Enter: () => {
        probe = { u: 0, v: 0, eye: 0 };
        inspect();
        annotations();
      },
    }[event.key];
    if (fn) {
      event.preventDefault();
      if (event.key !== " ") pause();
      fn();
    }
  });

  for (const id of ["audit", "about"])
    listen(id, "click", () => {
      pause();
      $("method").showModal();
    });
  listen("save", "click", () => {
    pause();
    put("exportStatus", "");
    $("exports").showModal();
  });
  function download(blob, file) {
    const link = document.createElement("a");
    const url = URL.createObjectURL(blob);
    link.href = url;
    link.download = file;
    link.click();
    setTimeout(() => URL.revokeObjectURL(url), 2000);
  }
  listen("json", "click", () => {
    const exported = {
      ...job,
      pose: selectedPose(),
      probes_uv: probe ? [[probe.u, probe.v]] : job.probes_uv,
    };
    download(new Blob([JSON.stringify(exported)], { type: "application/json" }), "observer.json");
    put("exportStatus", "optics-lab run observer.json");
  });
  listen("png", "click", () => {
    if (!lastFrame || lastFrame.revision !== revision || !lastFrame.fine) {
      put(
        "exportStatus",
        t("Wait for the refined image and try again.", "Дождитесь уточнения и нажмите ещё раз."),
      );
      return;
    }
    canvas.toBlob((blob) => {
      if (blob) download(blob, "observer-" + mode + ".png");
    }, "image/png");
  });
  document.addEventListener("visibilitychange", () => {
    if (document.hidden) pause();
  });
  let resize;
  new ResizeObserver(() => {
    annotations();
    clearTimeout(resize);
    resize = setTimeout(() => {
      if (lastFrame && !playing && !frame && !dirty) {
        qualityDue = true;
        queue();
      }
    }, 200);
  }).observe($("frames"));
  const workerJob = {
    ...job,
    specimens: job.specimens.map((s) => ({
      ...s,
      emitters: s.emitters.map((e) =>
        e.kind === "grid" ? { kind: e.kind, cells: e.cells, dense: Optics.unpack(e) } : e,
      ),
    })),
  };
  sync();
  allocate();
  changed();
})();
