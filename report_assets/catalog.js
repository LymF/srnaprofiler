  // ==== catalog report (report --catalog) ====
  // report_catalog.py splices this file into app.js in place of its start-up block, so it runs
  // inside the same closure and reuses its helpers (h, sv, figure, hits, trackFigure, figLogo,
  // figSeqs, ...). The payload is documented at the top of report_catalog.py.
  var GROUPS = D.groups || [], LIBS = D.libs || [];
  var STATES = ["absent", "detected", "confirmed", "discordant", "unevaluable"];
  var GROUP_FILL = ["#2f86d6", "#e0921c", "#7c4dff", "#108041", "#EA2627", "#0099CC", "#996631", "#475569"];
  var groupSize = GROUPS.map(function (g, gi) {
    return LIBS.filter(function (l) { return l.g === gi; }).length;
  });
  function gFill(gi) { return GROUP_FILL[gi % GROUP_FILL.length]; }
  function nDetGroups(r) { return r.dg.filter(function (x) { return x > 0; }).length; }
  function stateChip(code) {
    var st = STATES[code] || "absent";
    var e = h("span", "rpt-cat-st st-" + st, T("cat.state." + st));
    e.setAttribute("title", T("cat.state.tip." + st));
    return e;
  }
  function short(s, n) { s = String(s); return s.length > n ? s.slice(0, n - 1) + "…" : s; }
  function libsInOrder() {
    var out = [];
    GROUPS.forEach(function (g, gi) { LIBS.forEach(function (l, j) { if (l.g === gi) { out.push(j); } }); });
    return out;
  }

  // ---- per-library figures: per group, the libraries overlaid in one panel (thin lines, thick group
  // mean), then a heatmap with one row per library (each row on its own maximum); a library's name
  // opens it alone as a full plot. Every library shares the x axis.
  // o: title, tip, n, file, live, legend, nx, mirror (sense up / antisense down), kind of the single
  //    plot "bars" | "line", series(j) -> null | {v} | {up, dn} already in the figure's unit,
  //    count(j) reads or pairs the row rests on, countText(j), low (rows under it are faded), fmt(v),
  //    ylab, base (a reference line, e.g. 1 for an enrichment), hi (bin marked red), marks (dashed bins),
  //    xlab(i), ticks(cols), xtitle
  var HEAT_LO = [241, 245, 249], HEAT_HI = [23, 50, 120];
  function heatFill(t) {
    t = Math.max(0, Math.min(1, t || 0));
    return "rgb(" + [0, 1, 2].map(function (k) { return Math.round(HEAT_LO[k] + (HEAT_HI[k] - HEAT_LO[k]) * t); }).join(",") + ")";
  }
  // a value already in percent
  function pctv(v) { return T("ui.unit.pct", {v: (Math.round(v * 10) / 10).toFixed(1)}); }
  function libGroupsFigure(o) {
    var PH = o.mirror ? 132 : 112, RH = 16, GH = 26, EH = 150, GAPG = 26, TOP = 6, BOT = 44, LBL = 136, RT = 104;
    var LOW = o.low || 0, open = -1, redraw = null, btns = {}, refocus = -1;
    var order = libsInOrder(), S = {};
    order.forEach(function (j) { S[j] = o.series(j); });
    function flat(j) {
      var s = S[j];
      return !s ? null : s.v ? s.v : s.up.map(function (x, i) { return x + s.dn[i]; });
    }
    function low(j) { return !(o.count(j) >= LOW); }
    function members(gi) { return order.filter(function (j) { return LIBS[j].g === gi; }); }
    function heightOf() {
      var y = TOP;
      GROUPS.forEach(function (g, gi) {
        var m = members(gi);
        if (!m.length) { return; }
        y += GH + PH + 10 + m.length * RH + GAPG;
        if (m.indexOf(open) >= 0) { y += EH; }
      });
      return y + BOT;
    }
    // one y scale for every group panel (the units are normalised); faded libraries do not set it
    function topOf() {
      var m = 0, any = 0;
      order.forEach(function (j) {
        var s = S[j];
        if (!s) { return; }
        var v = s.v ? maxOf(s.v) : Math.max(maxOf(s.up), maxOf(s.dn));
        if (!low(j)) { m = Math.max(m, v); any = 1; }
      });
      if (!any) { order.forEach(function (j) { var f = flat(j); if (f) { m = Math.max(m, maxOf(f)); } }); }
      return Math.max(m, o.base || 0);
    }
    function baseLine(svg, xa, xb, yv) {
      svg.appendChild(sv("line", {x1: f2(xa), x2: f2(xb), y1: f2(yv), y2: f2(yv), stroke: INK2, "stroke-width": 1,
        "stroke-dasharray": "2 3", "class": "base"}));
    }
    function withD(att, d) {
      var o2 = {d: d};
      Object.keys(att).forEach(function (k) { o2[k] = att[k]; });
      return o2;
    }
    function linePath(cols, vals, yOf) {
      var d = "";
      for (var i = 0; i < vals.length; i++) {
        d += (i ? "L" : "M") + f2((cols[i][0] + cols[i][1]) / 2) + "," + f2(yOf(vals[i]));
      }
      return d;
    }
    function meanOf(js, key) {
      var use = js.filter(function (j) { return S[j] && !low(j); });
      if (!use.length) { use = js.filter(function (j) { return S[j]; }); }
      if (!use.length) { return null; }
      var out = [];
      for (var i = 0; i < o.nx; i++) {
        var t = 0;
        use.forEach(function (j) { t += S[j][key][i] || 0; });
        out.push(t / use.length);
      }
      return out;
    }
    function vlines(svg, cols, list, y0, y1, color, cls) {
      (list || []).forEach(function (i) {
        if (i === null || i === undefined || i >= o.nx) { return; }
        var xm = (cols[i][0] + cols[i][1]) / 2;
        svg.appendChild(sv("line", {x1: f2(xm), x2: f2(xm), y1: f2(y0), y2: f2(y1), stroke: color,
          "stroke-width": 1, "stroke-dasharray": "4 4", "class": cls}));
      });
    }
    function tipRows(js, i) {
      return js.map(function (j) {
        var s = S[j], v = !s ? T("ui.na") : o.mirror ? o.fmt(s.up[i]) + " / −" + o.fmt(s.dn[i]) : o.fmt(s.v[i]);
        return {key: gFill(LIBS[j].g), value: v, label: LIBS[j].s + " (" + o.countText(j) + ")"};
      });
    }
    function rowClick(e, svg, rowsY) {
      if (!e.addEventListener) { return; }
      e.addEventListener("click", function (ev) {
        var bb = svg.getBoundingClientRect(), yy = (ev.clientY || 0) - bb.top;
        for (var k = 0; k < rowsY.length; k++) {
          if (yy >= rowsY[k][0] && yy < rowsY[k][0] + RH) { toggle(rowsY[k][1]); return; }
        }
      });
    }
    function toggle(j) {
      open = open === j ? -1 : j;
      refocus = j;
      if (redraw) { redraw(true); }
    }
    function draw(svg, W) {
      var H = heightOf(), x0 = LBL, x1 = W - RT, cols = slots(x0, x1, o.nx), y = TOP, top = topOf();
      var tk = ticks(top, 3), tickX = o.ticks(cols);
      svg.setAttribute("height", H);
      svg.setAttribute("viewBox", "0 0 " + W + " " + H);
      if (svg.firstChild && svg.firstChild.setAttribute) { svg.firstChild.setAttribute("height", H); }
      btns = {};
      GROUPS.forEach(function (g, gi) {
        var js = members(gi);
        if (!js.length) { return; }
        var gy = y;
        svg.appendChild(sv("rect", {x: 8, y: f2(y + 8), width: 10, height: 10, rx: 2, fill: gFill(gi)}));
        svg.appendChild(text(24, y + 17, g + " · " + T("cat.fig.libs", {n: js.length}), {fill: INK, weight: 500, cls: "sub"}));
        y += GH;
        // panel
        var p0 = y, p1 = y + PH, mid = (p0 + p1) / 2;
        tickX.forEach(function (t) {
          svg.appendChild(sv("line", {x1: f2(t[0]), x2: f2(t[0]), y1: f2(p0), y2: f2(p1), stroke: GRID, "class": "grid"}));
        });
        var yOf, yDn;
        if (o.mirror) {
          yGrid(svg, x0, x1, mid, PH / 2, -1, tk);
          yGrid(svg, x0, x1, mid, PH / 2, 1, tk, true);
          zeroLine(svg, x0, x1, mid);
          yOf = function (v) { return mid - Math.min(v, tk.top) / tk.top * PH / 2; };
          yDn = function (v) { return mid + Math.min(v, tk.top) / tk.top * PH / 2; };
        } else {
          yGrid(svg, x0, x1, p1, PH, -1, tk);
          zeroLine(svg, x0, x1, p1);
          yOf = function (v) { return p1 - Math.min(v, tk.top) / tk.top * PH; };
        }
        if (o.base) { baseLine(svg, x0, x1, yOf(o.base)); }
        vlines(svg, cols, [o.hi], p0, p1, PP_RED, "hi");
        vlines(svg, cols, o.marks, p0, p1, PERIOD_RED, "period");
        yTitle(svg, o.ylab, (p0 + p1) / 2);
        js.forEach(function (j) {
          var s = S[j];
          if (!s) { return; }
          var faded = low(j), att = {fill: "none", stroke: gFill(gi), "stroke-width": 1.1,
            "stroke-opacity": faded ? 0.18 : 0.45, "stroke-linejoin": "round", "class": "mk-line lib"};
          if (o.mirror) {
            svg.appendChild(sv("path", withD(att, linePath(cols, s.up, yOf))));
            svg.appendChild(sv("path", withD(att, linePath(cols, s.dn, yDn))));
          } else {
            svg.appendChild(sv("path", withD(att, linePath(cols, s.v, yOf))));
          }
        });
        var keys = o.mirror ? [["up", yOf], ["dn", yDn]] : [["v", yOf]];
        keys.forEach(function (k) {
          var mv = meanOf(js, k[0]);
          if (mv) {
            svg.appendChild(sv("path", {d: linePath(cols, mv, k[1]), fill: "none", stroke: gFill(gi), "stroke-width": 2.4,
              "stroke-linejoin": "round", "class": "mk-line mean"}));
          }
        });
        y = p1 + 10;
        // heatmap rows (and the opened library under its row)
        var rowsY = [], ey = null;
        js.forEach(function (j) {
          var f = flat(j), m = f ? maxOf(f) : 0, faded = low(j), ry = y;
          for (var i = 0; i < o.nx; i++) {
            var c = sv("rect", {x: f2(cols[i][0]), y: f2(ry), width: f2(Math.max(0.5, cols[i][1] - cols[i][0] + 0.3)),
              height: RH - 2, fill: m > 0 ? heatFill(f[i] / m) : SURF, "class": "rpt-cat-heat"});
            if (faded) { c.setAttribute("fill-opacity", "0.35"); }
            svg.appendChild(c);
          }
          if (!f) {
            svg.appendChild(text(x0 + 6, ry + RH - 5, T("cat.strip.none"), {cls: "tk-y"}));
          }
          svg.appendChild(sv("rect", {x: 8, y: f2(ry + 2), width: 4, height: RH - 6, fill: gFill(gi)}));
          var isOpen = open === j;
          svg.appendChild(text(LBL - 8, ry + RH - 4.5, (isOpen ? "▾ " : "▸ ") + short(LIBS[j].s, 15),
            {anchor: "end", cls: "tk-y", fill: faded ? GREY60 : INK2}));
          svg.appendChild(text(x1 + 8, ry + RH - 4.5, o.countText(j), {cls: "tk-y", fill: faded ? GREY60 : INK2}));
          // the name and the count are one button: open or close this library alone
          var b = sv("rect", {x: 0, y: f2(ry), width: f2(x0 - 2), height: RH, fill: "transparent",
            "class": "rpt-cat-rowbtn", role: "button", tabindex: 0, "data-lib": String(j),
            "aria-expanded": isOpen ? "true" : "false", "aria-label": T("cat.lf.btn", {lib: LIBS[j].s})});
          b.appendChild(sv("title", {}, T("cat.lf.btn", {lib: LIBS[j].s})));
          b.addEventListener("click", function () { toggle(j); });
          b.addEventListener("keydown", function (ev) {
            if (ev.key === "Enter" || ev.key === " ") { if (ev.preventDefault) { ev.preventDefault(); } toggle(j); }
          });
          svg.appendChild(b);
          btns[j] = b;
          y += RH;
          rowsY.push([ry, j]);
          if (isOpen && S[j]) { ey = [y]; y = single(svg, j, cols, x0, x1, y); ey.push(y); } else if (isOpen) { y += EH; }
        });
        // a click on a heatmap row (anywhere along it) opens that library; hover keeps the tooltip
        hits(svg, cols, gy + GH, y, function (i) { return {head: o.xlab(i), rows: tipRows(js, i)}; })
          .forEach(function (e) { rowClick(e, svg, rowsY); });
        // the opened library's own tooltips sit on top of the group's
        if (ey) { hits(svg, cols, ey[0], ey[1], function (i) { return {head: o.xlab(i), rows: tipRows([open], i)}; }); }
        y += GAPG;
      });
      xTicks(svg, tickX, H - BOT + 16);
      svg.appendChild(text((x0 + x1) / 2, H - 6, o.xtitle, {anchor: "middle", cls: "xl"}));
      if (refocus >= 0 && btns[refocus] && btns[refocus].focus) { var rf = btns[refocus]; refocus = -1; window.setTimeout(function () { rf.focus(); }, 0); }
      return H;
    }
    // one library alone, on its own y scale
    function single(svg, j, cols, x0, x1, y) {
      var s = S[j], a = y + 12, b = y + EH - 14, gi = LIBS[j].g, slot = (x1 - x0) / o.nx;
      var bw = Math.max(1, Math.min(BAR_MAX, slot - GAP));
      svg.appendChild(sv("rect", {x: f2(x0), y: f2(y + 4), width: f2(x1 - x0), height: EH - 8, fill: "#f7fafc",
        "class": "rpt-cat-open"}));
      var mv = o.mirror ? Math.max(maxOf(s.up), maxOf(s.dn)) : maxOf(s.v), tk = ticks(Math.max(mv, o.base || 0), 3);
      if (o.mirror) {
        var mid = (a + b) / 2, half = (b - a) / 2;
        yGrid(svg, x0, x1, mid, half, -1, tk);
        yGrid(svg, x0, x1, mid, half, 1, tk, true);
        zeroLine(svg, x0, x1, mid);
        for (var i = 0; i < o.nx; i++) {
          [["+", s.up[i], -1], ["-", s.dn[i], 1]].forEach(function (p) {
            var len = p[1] / tk.top * half;
            if (len >= 0.5) {
              svg.appendChild(segRect(cols[i][0] + (slot - bw) / 2, mid, mid + p[2] * len, bw, "mk-bar", STRAND_FILL[p[0]]));
            }
          });
        }
      } else if (o.kind === "bars") {
        yGrid(svg, x0, x1, b, b - a, -1, tk);
        zeroLine(svg, x0, x1, b);
        for (var k = 0; k < o.nx; k++) {
          var hb = s.v[k] / tk.top * (b - a);
          if (hb >= 0.5) {
            svg.appendChild(segRect(cols[k][0] + (slot - bw) / 2, b, b - hb, bw, "mk-bar", o.hi === k ? PP_RED : gFill(gi)));
          }
        }
      } else {
        yGrid(svg, x0, x1, b, b - a, -1, tk);
        zeroLine(svg, x0, x1, b);
        if (o.base) { baseLine(svg, x0, x1, b - o.base / tk.top * (b - a)); }
        vlines(svg, cols, o.marks, a, b, PERIOD_RED, "period");
        svg.appendChild(sv("path", {d: linePath(cols, s.v, function (v) { return b - v / tk.top * (b - a); }), fill: "none",
          stroke: gFill(gi), "stroke-width": 1.8, "stroke-linejoin": "round", "class": "mk-line"}));
      }
      svg.appendChild(text(x0 + 8, a + 2, LIBS[j].s + " · " + o.countText(j), {cls: "sub", fill: INK}));
      return y + EH;
    }
    function est() {
      var y = TOP;
      GROUPS.forEach(function (g, gi) { var m = members(gi); if (m.length) { y += GH + PH + 10 + m.length * RH + GAPG; } });
      return y + BOT;
    }
    var el = figure({title: o.title, n: o.n, tip: o.tip, legend: (o.legend || []).concat([
        {kind: "none", label: o.meaning},
        {kind: "none", label: T("cat.lf.how")}]).concat(LOW > 0 ? [{kind: "none", label: o.lowText}] : []),
      height: est(), draw: draw, file: o.file, wide: true, live: o.live,
      setup: function (api) { redraw = api.render; },
      table: function () {
        var out = [];
        for (var i = 0; i < o.nx; i++) {
          out.push([o.xlab(i)].concat(order.map(function (j) {
            var s = S[j];
            if (!s) { return T("ui.na"); }
            return o.mirror ? o.fmt(s.up[i]) + " / " + o.fmt(s.dn[i]) : o.fmt(s.v[i]);
          })));
        }
        return {head: [o.xtitle + " · " + o.ylab].concat(order.map(function (j) { return LIBS[j].s; })), rows: out};
      }});
    // the legend carries sentences here: catalog.css lets them wrap
    el.classList.add("rpt-cat-lf");
    return el;
  }

  // ---- overview ----
  function libTable() {
    var head = [T("cat.th.sample"), T("cat.th.group"), T("cat.th.size"), T("cat.th.incat"), T("cat.th.share")];
    var body = libsInOrder().map(function (j) {
      var l = LIBS[j];
      return [l.s, GROUPS[l.g], num(l.t), num(l.cr), l.t ? pct1(l.cr / l.t) : T("ui.na")];
    });
    return h("div", "rpt-card rpt-srna-scroll", dataTable(head, body, 2));
  }
  function lengthStrips() {
    if (!LIBS.length || !LIBS[0].lq) { return note(T("cat.ov.nolengths")); }
    var n = LIBS[0].lq.length;
    return libGroupsFigure({title: T("cat.ov.lengths"), tip: T("cat.ov.lengths.note"),
      n: T("cat.fig.libs", {n: LIBS.length}), file: T("ui.brand") + "_lengths", nx: n, kind: "bars",
      live: ovLive, ylab: T("cat.lf.y.share"), meaning: T("cat.lf.m.len"),
      series: function (j) {
        var q = LIBS[j].lq, t = q ? sum(q) : 0;
        return t > 0 ? {v: q.map(function (x) { return 100 * x / t; })} : null;
      },
      count: function (j) { return sum(LIBS[j].lq || []); },
      countText: function (j) { return T("cat.strip.reads", {n: num(sum(LIBS[j].lq || []))}); },
      fmt: pctv,
      xlab: function (i) { return T("ui.unit.nt", {v: lqLabel(i, n)}); },
      ticks: function (cols) {
        var out = [];
        for (var i = 0; i < n; i++) { if (i % 4 === 1 || i === 0 || i === n - 1) { out.push([(cols[i][0] + cols[i][1]) / 2, lqLabel(i, n)]); } }
        return out;
      },
      xtitle: T("ui.axis.length")});
  }
  function heatColor(v) {
    if (v === null || v === undefined) { return GRID; }
    var a = Math.max(-1, Math.min(1, v)), c = a >= 0 ? [47, 134, 214] : [224, 146, 28], t = Math.abs(a);
    return "rgb(" + [0, 1, 2].map(function (k) { return Math.round(255 + (c[k] - 255) * t); }).join(",") + ")";
  }
  function heatmap() {
    var n = LIBS.length, order = libsInOrder(), LB = 120;
    if (n < 2) { return emptyMsg(T("ui.na")); }
    // the height is fixed before the width is known: cells are at most CELL, so the grid always fits
    var CELL = 36;
    return sized(8 + n * CELL + 40, T("cat.ov.sim"), function (svg, W) {
      var cell = Math.max(10, Math.min(CELL, Math.floor((W - LB - 8) / n))), x0 = LB, y0 = 8;
      order.forEach(function (a, r) {
        svg.appendChild(text(x0 - 8, y0 + r * cell + cell / 2 + 4.5, short(LIBS[a].s, 14), {anchor: "end", cls: "tk-y"}));
        order.forEach(function (b, c) {
          var v = D.sim[a][b], x = x0 + c * cell, y = y0 + r * cell;
          var rc = sv("rect", {x: x, y: y, width: cell - 1, height: cell - 1, fill: heatColor(v), "class": "rpt-cat-cell"},
            sv("title", {}, T("cat.ov.sim.tip", {a: LIBS[a].s, b: LIBS[b].s, v: v === null ? T("ui.na") : v.toFixed(2)})));
          svg.appendChild(rc);
          if (cell >= 32 && v !== null) {
            svg.appendChild(text(x + cell / 2, y + cell / 2 + 4, v.toFixed(2), {anchor: "middle",
              fill: Math.abs(v) > 0.6 ? "#ffffff" : INK, cls: "dl"}));
          }
        });
        // the group of each library, as a colour bar beside its row
        svg.appendChild(sv("rect", {x: x0 - 6, y: y0 + r * cell, width: 3, height: cell - 1, fill: gFill(LIBS[a].g)}));
      });
      order.forEach(function (b, c) {
        svg.appendChild(sv("rect", {x: x0 + c * cell, y: y0 + n * cell + 2, width: cell - 1, height: 3, fill: gFill(LIBS[b].g)}));
      });
      var lx = x0, ly = y0 + n * cell + 22;
      [[-1, "−1"], [0, "0"], [1, "1"]].forEach(function (p, k) {
        svg.appendChild(sv("rect", {x: lx + k * 60, y: ly - 10, width: 14, height: 12, fill: heatColor(p[0]), stroke: GRID}));
        svg.appendChild(text(lx + k * 60 + 20, ly, "ρ " + p[1], {cls: "tk-x"}));
      });
    });
  }
  function byGroupTable() {
    var classes = Object.keys(D.counts).sort();
    Object.keys(D.by_group).forEach(function (g) {
      Object.keys(D.by_group[g]).forEach(function (c) { if (classes.indexOf(c) < 0) { classes.push(c); } });
    });
    var all = {};
    rows.forEach(function (r) { all[r.c] = (all[r.c] || 0) + 1; });
    var head = [T("cat.th.class")].concat(GROUPS, [T("cat.th.catalog")]);
    var body = classes.map(function (c) {
      return [c].concat(GROUPS.map(function (g) { return num((D.by_group[g] || {})[c] || 0); }), [num(all[c] || 0)]);
    });
    return h("div", "rpt-card rpt-srna-scroll", dataTable(head, body, 1));
  }
  function renderCatOverview() {
    var box = clear(document.getElementById("sec-overview"));
    var variable = rows.filter(function (r) { return r.c === "variable"; }).length;
    var one = rows.filter(function (r) { return nDetGroups(r) === 1; }).length;
    add(box, [
      heading(T("cat.ov.title"), T("cat.ov.sub", {libs: num(LIBS.length), groups: num(GROUPS.length),
        loci: num(META.n_total)}), "rpt-srna-enter"),
      h("div", "rpt-srna-say", T("cat.ov.say", {shown: num(rows.length), detail: num(META.n_detail)})),
      h("div", "rpt-stats-grid", [
        stat(T("cat.stat.loci"), num(META.n_total), T("cat.stat.loci.sub"), "accent"),
        stat(T("cat.stat.libs"), num(LIBS.length), GROUPS.length + " " + T("cat.stat.groups").toLowerCase()),
        stat(T("cat.stat.variable"), num(variable), T("cat.stat.variable.sub"), "warn"),
        stat(T("cat.stat.one"), num(one), T("cat.stat.one.sub"))]),
      h("h3", "rpt-srna-h", T("cat.ov.libs")), note(T("cat.ov.libs.note")), libTable(),
      h("div", "rpt-srna-figs", [lengthStrips()]),
      h("h3", "rpt-srna-h", T("cat.ov.sim")), note(T("cat.ov.sim.note", {n: num(META.n_total)})),
      h("div", "rpt-card", h("div", "rpt-card__body", heatmap())),
      h("div", "rpt-srna-grid", [
        card(T("cat.ov.classes"), [donut(D.counts), note(T("cat.ov.classes.note"))]),
        card(T("cat.ov.bygroup"), [byGroupTable(), note(T("cat.ov.bygroup.note"))])])]);
  }

  // ---- loci table ----
  var cv = {cls: "all", one: false, vr: false, disc: false, sort: "det", page: 0};
  var catFocus = null;
  function catFiltered() {
    var out = [];
    rows.forEach(function (r, i) {
      if (cv.cls !== "all" && r.c !== cv.cls) { return; }
      if (cv.one && nDetGroups(r) !== 1) { return; }
      if (cv.vr && r.c !== "variable") { return; }
      if (cv.disc && !(r.x > 0)) { return; }
      out.push(i);
    });
    var cmp = {
      det: function (a, b) { return rows[b].t - rows[a].t || rows[b].k - rows[a].k || (rows[b].r || 0) - (rows[a].r || 0); },
      reads: function (a, b) { return (rows[b].r || 0) - (rows[a].r || 0); },
      disc: function (a, b) { return rows[b].x - rows[a].x || (rows[b].r || 0) - (rows[a].r || 0); },
      name: function (a, b) { return rows[a].n < rows[b].n ? -1 : rows[a].n > rows[b].n ? 1 : 0; }
    }[cv.sort];
    out.sort(cmp);
    return out;
  }
  function renderCatList() {
    var box = clear(document.getElementById("sec-clusters"));
    var refocus = null;
    function keep(e, key) {
      e.setAttribute("data-ctl", key);
      if (catFocus === key) { refocus = e; }
      return e;
    }
    function redo(key) { cv.page = 0; catFocus = key; renderCatList(); }
    var lhead = heading(T("cat.list.title"), T("cat.list.sub"));
    listH2 = lhead.firstChild.firstChild;
    add(box, lhead);
    var bar = h("div", "rpt-srna-filters");
    ["all"].concat(Object.keys(D.counts).sort()).forEach(function (c) {
      var b = button(c === "all" ? T("ui.all") : c + " (" + D.counts[c] + ")", "rpt-srna-chip" + (cv.cls === c ? " on" : ""));
      b.setAttribute("aria-pressed", cv.cls === c ? "true" : "false");
      keep(b, "cls:" + c);
      b.addEventListener("click", function () { cv.cls = c; redo("cls:" + c); });
      bar.appendChild(b);
    });
    box.appendChild(bar);
    var fl = h("div", "rpt-srna-filters");
    fl.setAttribute("role", "group");
    fl.setAttribute("aria-label", T("cat.f.aria"));
    [["one", "cat.f.one"], ["vr", "cat.f.var"], ["disc", "cat.f.disc"]].forEach(function (f) {
      var b = button(T(f[1]), "rpt-srna-chip" + (cv[f[0]] ? " on" : ""));
      b.setAttribute("aria-pressed", cv[f[0]] ? "true" : "false");
      keep(b, "f:" + f[0]);
      b.addEventListener("click", function () { cv[f[0]] = !cv[f[0]]; redo("f:" + f[0]); });
      fl.appendChild(b);
    });
    var sel = h("select", "rpt-srna-input");
    [["det", "cat.sort.det"], ["reads", "cat.sort.reads"], ["disc", "cat.sort.disc"], ["name", "cat.sort.name"]].forEach(function (o) {
      var op = h("option", "", T(o[1]));
      op.setAttribute("value", o[0]);
      if (cv.sort === o[0]) { op.setAttribute("selected", "selected"); }
      sel.appendChild(op);
    });
    sel.setAttribute("aria-label", T("cat.sort.aria"));
    keep(sel, "sort");
    sel.addEventListener("change", function () { cv.sort = sel.value; redo("sort"); });
    fl.appendChild(sel);
    box.appendChild(fl);

    var idx = catFiltered(), pages = Math.max(1, Math.ceil(idx.length / PAGE));
    if (cv.page >= pages) { cv.page = pages - 1; }
    var slice = idx.slice(cv.page * PAGE, cv.page * PAGE + PAGE);
    var shown = note(T("cat.shown", {n: num(idx.length), m: num(rows.length)}));
    shown.setAttribute("aria-live", "polite");
    box.appendChild(shown);
    var heads = [T("cat.th.locus"), T("ui.th.class")];
    GROUPS.forEach(function (g) { heads.push(g); });
    heads.push(T("cat.th.det"), T("cat.th.disc"), T("cat.th.reads"), "");
    var thead = h("tr", "", heads.map(function (t, j) {
      var th = h("th", j >= 2 && j < heads.length - 1 ? "num" : "", t);
      if (j >= 2 && j < 2 + GROUPS.length) { th.setAttribute("title", T("cat.th.groupcol.tip")); }
      return th;
    }));
    var tb = h("tbody");
    if (!slice.length) {
      var td = h("td", "", emptyMsg(T("cat.list.none")));
      td.setAttribute("colspan", String(heads.length));
      tb.appendChild(h("tr", "", td));
    }
    slice.forEach(function (i) {
      var r = rows[i], tr = h("tr", r.d ? "row" : "");
      if (r.d) {
        tr.setAttribute("tabindex", "0");
        tr.addEventListener("click", function () { openLocus(i); });
        tr.addEventListener("keydown", function (ev) {
          if (ev.key === "Enter" || ev.key === " ") { if (ev.preventDefault) { ev.preventDefault(); } openLocus(i); }
        });
      }
      var cells = [h("td", "", [h("strong", "rpt-srna-name", r.n), autoName(r) ? null : h("div", "rpt-srna-sub", where(r))]),
        h("td", "", [tag(r.c), r.c === "variable" ? h("div", "rpt-srna-sub", r.cg.map(function (c, gi) {
          return GROUPS[gi] + " " + (c || "–");
        }).join(", ")) : null])];
      GROUPS.forEach(function (g, gi) {
        var c = h("td", "num" + (r.dg[gi] ? "" : " rpt-cat-zero"), T("cat.th.detk", {d: r.dg[gi], n: groupSize[gi], k: r.kg[gi]}));
        cells.push(c);
      });
      cells.push(h("td", "num", r.t + "/" + LIBS.length), h("td", "num", String(r.x)), h("td", "num", num(r.r)),
        h("td", "rpt-srna-sub", r.d ? "" : T("cat.row.nodetail")));
      add(tr, cells);
      tb.appendChild(tr);
    });
    box.appendChild(h("div", "rpt-card rpt-srna-scroll", h("table", "rpt-srna-table", [h("thead", "", thead), tb])));
    var pg = h("div", "rpt-srna-filters"), prev = button(T("ui.page.prev")), next = button(T("ui.page.next"));
    if (cv.page <= 0) { prev.setAttribute("disabled", "disabled"); }
    if (cv.page >= pages - 1) { next.setAttribute("disabled", "disabled"); }
    keep(prev, "prev");
    keep(next, "next");
    prev.addEventListener("click", function () { cv.page -= 1; catFocus = "prev"; renderCatList(); });
    next.addEventListener("click", function () { cv.page += 1; catFocus = "next"; renderCatList(); });
    add(pg, [prev, h("span", "rpt-srna-note", T("cat.page.info", {p: cv.page + 1, pages: pages, n: num(idx.length)})), next]);
    box.appendChild(pg);
    box.appendChild(note(T("cat.th.groupcol.tip")));
    if (refocus && refocus.hasAttribute && refocus.hasAttribute("disabled")) { refocus = null; }
    if (refocus && refocus.focus) { refocus.focus(); }
    catFocus = null;
  }

  // ---- locus page ----
  function statesTable(d) {
    var head = [T("cat.th.sample"), T("cat.th.state"), T("ui.th.reads"), T("cat.th.rpm"), T("cat.th.libcls")];
    var tb = h("tbody");
    GROUPS.forEach(function (g, gi) {
      var th = h("th", "rpt-cat-grouprow", [h("span", "rpt-cat-gsw"), g + " · " + T("cat.th.groupavg") + ": " +
        (d.gc[gi] || T("ui.na")) + ", " + exact(d.gr[gi]) + " " + T("ui.th.reads").toLowerCase()]);
      th.firstChild.style.background = gFill(gi);
      th.setAttribute("colspan", String(head.length));
      th.setAttribute("scope", "colgroup");
      tb.appendChild(h("tr", "", th));
      LIBS.forEach(function (l, j) {
        if (l.g !== gi) { return; }
        tb.appendChild(h("tr", "", [h("td", "", l.s), h("td", "", stateChip(parseInt(d.st.charAt(j), 10))),
          h("td", "num", exact(d.rd[j])), h("td", "num", val(d.rp[j])), h("td", "", d.lc[j] || T("ui.na"))]));
      });
    });
    var tr = h("tr", "", head.map(function (t, j) { return h("th", j === 2 || j === 3 ? "num" : "", t); }));
    return h("div", "rpt-card rpt-srna-scroll", h("table", "rpt-srna-table", [h("thead", "", tr), tb]));
  }
  function rpmFigure(d, r) {
    var order = libsInOrder();
    function draw(svg, W, H) {
      var x0 = LEFT, x1 = W - RIGHT, y0 = 16, y1 = H - 58, len = y1 - y0;
      var tk = ticks(maxOf(d.rp.map(function (v) { return v || 0; })), 3);
      yGrid(svg, x0, x1, y1, len, -1, tk);
      zeroLine(svg, x0, x1, y1);
      var cols = slots(x0, x1, order.length);
      order.forEach(function (j, k) {
        var x = (cols[k][0] + cols[k][1]) / 2, v = d.rp[j] || 0, present = d.st.charAt(j) !== "0";
        svg.appendChild(tagMark(sv("circle", {cx: f2(x), cy: f2(y1 - v / tk.top * len), r: 6,
          fill: present ? gFill(LIBS[j].g) : SURF, stroke: gFill(LIBS[j].g), "stroke-width": 2, "class": "mk-dot"}), k));
      });
      // group names under their libraries
      GROUPS.forEach(function (g, gi) {
        var ks = order.map(function (j, k) { return LIBS[j].g === gi ? k : -1; }).filter(function (k) { return k >= 0; });
        if (!ks.length) { return; }
        var xa = cols[ks[0]][0], xb = cols[ks[ks.length - 1]][1];
        hline(svg, xa + 4, xb - 4, y1 + 10, gFill(gi), "grp");
        svg.appendChild(text((xa + xb) / 2, y1 + 28, short(g, Math.max(4, Math.floor((xb - xa) / 8))), {anchor: "middle", cls: "tk-x"}));
      });
      xTitle(svg, T("cat.th.group"), W, H - 6);
      yTitle(svg, T("cat.th.rpm"), (y0 + y1) / 2);
      hits(svg, cols, y0, y1, function (k) {
        var j = order[k];
        return {head: LIBS[j].s + " · " + GROUPS[LIBS[j].g], rows: [{key: gFill(LIBS[j].g),
          label: T("cat.tip.rpm", {v: val(d.rp[j]), reads: exact(d.rd[j]),
            state: T("cat.state." + STATES[parseInt(d.st.charAt(j), 10)])})}]};
      });
    }
    return figure({title: T("cat.fig.rpm"), n: T("cat.fig.libs", {n: LIBS.length}), tip: T("cat.fig.rpm.tip"),
      legend: GROUPS.map(function (g, gi) { return {kind: "sw", color: gFill(gi), label: g}; }).concat(
        [{kind: "none", label: T("cat.state.absent") + ": ○"}]),
      height: 300, wide: true, draw: draw, file: fileName(r, "rpm"),
      table: function () {
        return {head: [T("cat.th.sample"), T("cat.th.group"), T("cat.th.rpm"), T("ui.th.reads"), T("cat.th.state")], left: 2,
          rows: order.map(function (j) {
            return [LIBS[j].s, GROUPS[LIBS[j].g], val(d.rp[j]), exact(d.rd[j]), T("cat.state." + STATES[parseInt(d.st.charAt(j), 10)])];
          })};
      }});
  }
  // the library strips are packed one character per value (report_catalog.pack)
  var PACK = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz-_";
  function unpack(pair, n) {
    var m = pair ? pair[0] : 0, s = pair ? pair[1] || "" : "", out = [];
    for (var i = 0; i < n; i++) { out.push(i < s.length ? PACK.indexOf(s.charAt(i)) * m / 63 : 0); }
    return out;
  }
  // a row under LOW reads (or pairs) is faded and does not set the panels' y scale
  var LOW_READS = 20, LOW_PAIRS = 20;
  function libFigures(d, r) {
    var L = d.L;
    if (!L || L.err) { return [emptyMsg(T("cat.fig.err"))]; }
    var libs = L.lib, nb = L.nb, s0 = L.s, b = L.b;
    function has(j) { var x = libs[j]; return x && x.n; }
    function reads(j) { return has(j) ? d.rd[j] || 0 : 0; }
    function readsText(j) { return has(j) ? T("cat.strip.reads", {n: exact(d.rd[j])}) : T("cat.strip.none"); }
    function pairsOf(key) { return function (j) { var x = libs[j]; return x && x[key] > 0 ? x[key] : 0; }; }
    function pairsText(key) {
      return function (j) { var x = libs[j]; return x && x[key] > 0 ? T("cat.strip.pairs", {n: val(x[key])}) : T("cat.strip.nopairs"); };
    }
    function tickEvery(n, step) {
      return function (cols) {
        var out = [];
        for (var i = 0; i < n; i++) { if ((i + 1) % step === 0 || i === 0) { out.push([(cols[i][0] + cols[i][1]) / 2, String(i + 1)]); } }
        return out;
      };
    }
    function x2(v) { return T("cat.lf.times", {v: (Math.round(v * 100) / 100).toFixed(2)}); }
    var binEnd = function (i) { return Math.min(s0 + (i + 1) * b, r.e); };
    var animal = META.kingdom !== "plant", period = PERIODS[r.c] || null, marks = [];
    (r.cg || []).forEach(function (c) { if (!period && PERIODS[c]) { period = PERIODS[c]; } });
    if (period) { for (var m = period; m <= 100; m += period) { marks.push(m - 1); } }
    var lo = 18, nlibs = T("cat.fig.libs", {n: LIBS.length});
    var lowR = T("cat.lf.low.reads", {n: LOW_READS}), lowP = T("cat.lf.low.pairs", {n: LOW_PAIRS});
    return [
      libGroupsFigure({title: T("cat.fig.cov"), tip: T("cat.fig.cov.tip"), n: nlibs, file: fileName(r, "cov"),
        nx: nb, mirror: true, ylab: T("cat.lf.y.cov"), meaning: T("cat.lf.m.cov"), low: LOW_READS, lowText: lowR,
        legend: strandLegend().concat([{kind: "none", label: T("ui.fig.bin", {b: num(b)})}]),
        series: function (j) {
          var x = libs[j], f = LIBS[j].t > 0 ? 1e6 / LIBS[j].t : 0;
          if (!has(j) || !f) { return null; }
          return {up: unpack(x.cv["+"], nb).map(function (v) { return v * f; }), dn: unpack(x.cv["-"], nb).map(function (v) { return v * f; })};
        },
        count: reads, countText: readsText, fmt: val,
        xlab: function (i) { return T("ui.tip.pos", {start: num(s0 + i * b + 1), end: num(binEnd(i))}); },
        ticks: function (cols) {
          var out = [], step = Math.max(1, Math.ceil(nb / 4));
          for (var i = 0; i < nb; i += step) { out.push([cols[i][0], num(s0 + i * b + 1)]); }
          return out;
        },
        xtitle: T("ui.axis.position", {chrom: r.h})}),
      libGroupsFigure({title: T("cat.fig.sizes"), tip: T("cat.fig.sizes.tip"), n: nlibs, file: fileName(r, "sizes"),
        nx: 18, mirror: true, ylab: T("cat.lf.y.share"), meaning: T("cat.lf.m.sizes"), low: LOW_READS, lowText: lowR,
        legend: strandLegend(),
        series: function (j) {
          if (!has(j)) { return null; }
          var x = libs[j], up = unpack(x.sz["+"], 18), dn = unpack(x.sz["-"], 18), t = sum(up) + sum(dn);
          if (!(t > 0)) { return null; }
          return {up: up.map(function (v) { return 100 * v / t; }), dn: dn.map(function (v) { return 100 * v / t; })};
        },
        count: reads, countText: readsText, fmt: pctv,
        xlab: function (i) { return T("ui.unit.nt", {v: lo + i}); },
        ticks: function (cols) {
          var out = [];
          for (var i = 0; i < 18; i += 3) { out.push([(cols[i][0] + cols[i][1]) / 2, String(lo + i)]); }
          return out;
        },
        xtitle: T("ui.axis.length")}),
      libGroupsFigure({title: T(animal ? "cat.fig.pp" : "cat.fig.pp.plant"), tip: T("cat.fig.pp.tip"), n: nlibs,
        file: fileName(r, "pp"), nx: 30, kind: "bars", hi: 9, ylab: T("cat.lf.y.pairs"), meaning: T("cat.lf.m.pp"),
        low: LOW_PAIRS, lowText: lowP,
        legend: [{kind: "dash", color: PP_RED, label: T("ui.fig.pp10")}],
        series: function (j) {
          if (!has(j)) { return null; }
          var v = unpack(libs[j].pp, 30), t = sum(v);
          return t > 0 ? {v: v.map(function (x) { return 100 * x / t; })} : null;
        },
        count: pairsOf("ppn"), countText: pairsText("ppn"), fmt: pctv,
        xlab: function (i) { return T("ui.tip.overlap", {x: i + 1}); },
        ticks: tickEvery(30, 5), xtitle: T("ui.axis.overlap")}),
      libGroupsFigure({title: T("cat.fig.ph"), tip: T("cat.fig.ph.tip"), n: nlibs, file: fileName(r, "ph"),
        nx: 100, kind: "line", marks: marks, base: 1, ylab: T("cat.lf.y.ph"), meaning: T("cat.lf.m.ph"),
        low: LOW_PAIRS, lowText: lowP,
        legend: period ? [{kind: "dash", color: PERIOD_RED, label: T("ui.fig.period", {p: period})}] : [],
        series: function (j) {
          if (!has(j)) { return null; }
          var v = unpack(libs[j].ph, 100), mean = sum(v) / 100;
          return mean > 0 ? {v: v.map(function (x) { return x / mean; })} : null;
        },
        count: pairsOf("phn"), countText: pairsText("phn"), fmt: x2,
        xlab: function (i) { return T("ui.tip.dist", {x: i + 1}); },
        ticks: tickEvery(100, 20), xtitle: T("ui.axis.distance")})];
  }
  // ---- miRNA predictions of the libraries (details[k].mi, report_catalog_mirna) ----
  var hpLive = [];
  function miOf(m, k) {
    var f = m.f[k] || {}, out = {}, key, st = f.p !== undefined ? m.P[f.p] : null;
    for (key in f) { if (Object.prototype.hasOwnProperty.call(f, key)) { out[key] = f[key]; } }
    if (st) { for (key in st) { if (Object.prototype.hasOwnProperty.call(st, key)) { out[key] = st[key]; } } }
    return out;
  }
  function miRes(res) {
    var ok = res === "Pass";
    var e = h("span", "rpt-cat-st " + (ok ? "st-confirmed" : res === "Fail" ? "st-discordant" : "st-absent"),
      res ? T(ok ? "cat.mi.pass" : res === "Fail" ? "cat.mi.fail" : "ui.na") : T("ui.na"));
    return e;
  }
  function mirnaSection(d, r) {
    var m = d.mi;
    if (!m || !m.pr || !m.pr.length) { return null; }
    var pos = {};
    libsInOrder().forEach(function (j, k) { pos[j] = k; });
    var ks = m.pr.map(function (p, k) { return k; }).sort(function (a, b) { return pos[m.pr[a][0]] - pos[m.pr[b][0]]; });
    var fig = h("div", "rpt-srna-figs"), drawn = h("p", "rpt-srna-note"), trs = {};
    var sel = h("select", "rpt-srna-input");
    sel.setAttribute("aria-label", T("cat.mi.select"));
    function draw(k) {
      live = live.filter(function (f) { return hpLive.indexOf(f) < 0; });
      var before = live.length, p = m.pr[k], lib = LIBS[p[0]], mi = miOf(m, p[7]);
      clear(fig);
      clear(drawn);
      add(drawn, T("cat.mi.drawn", {lib: lib.s, name: p[1], res: p[2] ? T(p[2] === "Pass" ? "cat.mi.pass" : "cat.mi.fail") : T("ui.na")}));
      var rr = {n: r.n + "_" + lib.s, h: r.h, s: r.s, e: r.e, c: r.c};
      fig.appendChild(mi.seq ? miFigure(mi, rr) : note(T("mi.noseq")));
      hpLive = live.slice(before);
      hpLive.forEach(function (f) { f.render(); });
      watch();
      Object.keys(trs).forEach(function (q) {
        var on = Number(q) === k;
        trs[q].className = "row" + (on ? " rpt-cat-on" : "");
        trs[q].setAttribute("aria-current", on ? "true" : "false");
      });
      var opts = sel.children || [];
      for (var o = 0; o < opts.length; o++) {
        if (opts[o].getAttribute("value") === String(k)) { opts[o].setAttribute("selected", "selected"); } else { opts[o].removeAttribute("selected"); }
      }
      sel.value = String(k);
    }
    var head = ["cat.th.sample", "cat.th.group", "cat.mi.th.res", "cat.mi.th.mat", "cat.mi.th.star", "cat.mi.th.score",
      "cat.mi.th.flags"].map(function (t, c) { return h("th", c >= 3 && c <= 5 ? "num" : "", T(t)); });
    var tb = h("tbody");
    ks.forEach(function (k) {
      var p = m.pr[k], lib = LIBS[p[0]];
      var tr = h("tr", "row", [h("td", "", lib.s), h("td", "", GROUPS[lib.g]), h("td", "", miRes(p[2])),
        h("td", "num", p[3] === null || p[3] === undefined ? T("ui.na") : exact(p[3])),
        h("td", "num", p[4] === null || p[4] === undefined ? T("ui.na") : exact(p[4])),
        h("td", "num", p[5] === null || p[5] === undefined ? T("ui.na") : String(p[5])),
        h("td", "rpt-srna-sub", p[6] || (p[2] === "Pass" ? "" : T("ui.na")))]);
      tr.setAttribute("tabindex", "0");
      tr.setAttribute("title", T("cat.mi.rowtip"));
      tr.addEventListener("click", function () { draw(k); });
      tr.addEventListener("keydown", function (ev) {
        if (ev.key === "Enter" || ev.key === " ") { if (ev.preventDefault) { ev.preventDefault(); } draw(k); }
      });
      trs[k] = tr;
      tb.appendChild(tr);
      var op = h("option", "", T("cat.mi.opt", {lib: lib.s, res: p[2] ? T(p[2] === "Pass" ? "cat.mi.pass" : "cat.mi.fail") : T("ui.na"),
        n: p[3] === null || p[3] === undefined ? T("ui.na") : exact(p[3])}));
      op.setAttribute("value", String(k));
      sel.appendChild(op);
    });
    sel.addEventListener("change", function () { draw(parseInt(sel.value, 10) || 0); });
    var npass = m.pr.filter(function (p) { return p[2] === "Pass"; }).length;
    var out = h("div", "", [h("h3", "rpt-srna-h", T("cat.mi.title")),
      note(T("cat.mi.note")),
      h("p", "rpt-srna-say", T("cat.mi.say", {n: m.pr.length, m: LIBS.length, p: npass})),
      h("div", "rpt-card rpt-srna-scroll", h("table", "rpt-srna-table", [h("thead", "", h("tr", "", head)), tb])),
      h("div", "rpt-srna-filters", h("label", "rpt-srna-lbl", [T("cat.mi.select") + " ", sel])), drawn, fig]);
    // drawn now at a default width; openLocus renders every live figure again once it is placed
    draw(m.b || 0);
    return out;
  }
  var groupLive = [];
  function groupFigures(d, r, gi, box) {
    live = live.filter(function (f) { return groupLive.indexOf(f) < 0; });
    var before = live.length;
    clear(box);
    var sig = (d.G || [])[gi];
    if (!sig || sig.err) { box.appendChild(emptyMsg(T("cat.fig.err"))); return; }
    if (sig.none) { box.appendChild(emptyMsg(T("ui.fig.noreads"))); return; }
    var dd = decode(sig), gr = {n: r.n + "_" + GROUPS[gi], h: r.h, s: r.s, e: r.e, c: d.gc[gi] || r.c};
    add(box, [
      trackFigure({letter: "", key: "en", bin: sig.en.b, start: sig.cv.s, title: T("ui.fig.ends"),
        tip: T("ui.fig.ends.tip"), ylab: T("ui.axis.ends"), height: 260, gap: true, wide: true}, sig, dd, gr),
      figLogo(sig, dd, gr), figSeqs(sig, gr)]);
    groupLive = live.slice(before);
    groupLive.forEach(function (f) { f.render(); });
    watch();
  }
  function openLocus(i) {
    var r = rows[i], d = D.details[String(i)];
    var box = clear(document.getElementById("sec-detail"));
    live.forEach(function (f) { if (f.stop) { f.stop(); } });
    live = [];
    groupLive = [];
    hpLive = [];
    var back = button(T("cat.locus.back"));
    back.addEventListener("click", function () {
      show("clusters");
      if (listH2) { listH2.setAttribute("tabindex", "-1"); listH2.focus({preventScroll: true}); }
    });
    box.appendChild(back);
    var h2 = h("h2", "", r.n);
    h2.setAttribute("tabindex", "-1");
    add(box, [h("div", "rpt-srna-head", [h2, tag(r.c)]),
      h("p", "rpt-srna-loc", T("cat.locus.sub", {where: where(r), t: r.t, n: LIBS.length, m: r.m}))]);
    var cg = h("p", "rpt-srna-loc", [T("cat.locus.bygroup") + ": "]);
    r.cg.forEach(function (c, gi) {
      add(cg, [gi ? " " : "", h("span", "rpt-cat-gcls", [GROUPS[gi] + " ", c ? tag(c) : h("span", "rpt-srna-sub", T("cat.locus.notcalled"))])]);
    });
    box.appendChild(cg);
    if (d && d.an) { box.appendChild(h("p", "rpt-srna-loc", [h("code", "", d.an), AN_OK.indexOf(r.an) >= 0 ? " " : "",
      AN_OK.indexOf(r.an) >= 0 ? h("span", "rpt-srna-an " + r.an, r.an) : null])); }
    if (!d) {
      box.appendChild(emptyMsg(T("cat.row.nodetail")));
      show("detail");
      h2.focus({preventScroll: true});
      return;
    }
    add(box, [h("h3", "rpt-srna-h", T("cat.locus.states")), note(T("cat.states.note")), statesTable(d)]);
    show("detail");
    h2.focus({preventScroll: true});
    var miBox = mirnaSection(d, r);
    if (miBox) { box.appendChild(miBox); }
    add(box, [h("div", "rpt-srna-figs", [rpmFigure(d, r)]), note(T("cat.strips.note")),
      h("div", "rpt-srna-figs", libFigures(d, r))]);
    var first = 0;
    for (var g = 0; g < GROUPS.length; g++) { if (r.dg[g] > 0) { first = g; break; } }
    var sel = h("select", "rpt-srna-input");
    GROUPS.forEach(function (gname, gi) {
      var op = h("option", "", gname);
      op.setAttribute("value", String(gi));
      if (gi === first) { op.setAttribute("selected", "selected"); }
      sel.appendChild(op);
    });
    sel.setAttribute("aria-label", T("cat.group.select"));
    var gbox = h("div", "rpt-srna-figs");
    sel.addEventListener("change", function () { groupFigures(d, r, parseInt(sel.value, 10) || 0, gbox); });
    add(box, [h("h3", "rpt-srna-h", T("cat.group.title")), note(T("cat.group.note")),
      h("div", "rpt-srna-filters", h("label", "rpt-srna-lbl", [T("cat.group.select") + " ", sel])), gbox]);
    live.forEach(function (f) { f.render(); });
    groupFigures(d, r, first, gbox);
  }

  function renderCatalog() {
    buildTabs();
    renderAbout();
    renderCatOverview();
    renderCatList();
    show("overview");
    ovLive.forEach(function (f) { f.render(); });
    watch();
  }
  renderCatalog();
