# Superficies NURBS / membranas tensadas.
#
# Una red de nu × nv puntos de control con pesos (NURBS racional, grado 3).
# Todas las coordenadas están en mm, locales al grupo (origen = 1.ª esquina).
#
# Parámetros que no tocan la red (se pueden cambiar sin perder la edición):
#   gravity  : descenso (mm) en el centro, con perfil de campana
#   inflate  : abombado (mm) en la dirección de la normal (presión del «soap skin»)
#   tension  : relajación 0-100 % (la red tiende a la superficie mínima)
# Huecos: anillos de nodos con coordenadas (u, v) sobre la superficie + un
# desplazamiento. Al mover un nodo de borde la red se ajusta (norma mínima) y
# la superficie lo sigue exactamente.

module ArqParam
  module Membrane
    TAG = 'Membranas'.freeze
    DEG = 3

    module_function

    # ------------------------------------------------------------- álgebra mínima
    def sub(a, b)
      [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
    end

    def add(a, b)
      [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
    end

    def mul(a, s)
      [a[0] * s, a[1] * s, a[2] * s]
    end

    def cross(a, b)
      [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
    end

    def len(a)
      Math.sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2])
    end

    def unit(a)
      l = len(a)
      l < 1e-12 ? [0.0, 0.0, 1.0] : [a[0] / l, a[1] / l, a[2] / l]
    end

    def lerp(a, b, t)
      [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t, a[2] + (b[2] - a[2]) * t]
    end

    # ------------------------------------------------------------- B-splines
    def degree(n)
      [DEG, n - 1].min
    end

    # Vector de nudos «clamped» uniforme.
    def knots(n)
      d = degree(n)
      k = Array.new(d + 1, 0.0)
      (1...(n - d)).each { |j| k << j.to_f / (n - d) }
      k + Array.new(d + 1, 1.0)
    end

    # Funciones base (n valores) en s.
    def basis(n, s, kn = nil)
      d = degree(n)
      kn ||= knots(n)
      s = [[s, 0.0].max, 1.0].min
      # tramo
      span = d
      span += 1 while span < n - 1 && s >= kn[span + 1] - 1e-12
      nn = Array.new(d + 1, 0.0)
      nn[0] = 1.0
      left = Array.new(d + 1, 0.0)
      right = Array.new(d + 1, 0.0)
      (1..d).each do |j|
        left[j] = s - kn[span + 1 - j]
        right[j] = kn[span + j] - s
        saved = 0.0
        (0...j).each do |r|
          den = right[r + 1] + left[j - r]
          tmp = den.abs < 1e-14 ? 0.0 : nn[r] / den
          nn[r] = saved + right[r + 1] * tmp
          saved = left[j - r] * tmp
        end
        nn[j] = saved
      end
      out = Array.new(n, 0.0)
      (0..d).each { |r| out[span - d + r] = nn[r] }
      out
    end

    def greville(n)
      kn = knots(n)
      d = degree(n)
      (0...n).map { |i| d.zero? ? 0.0 : (1..d).sum { |j| kn[i + j] } / d }
    end

    # ------------------------------------------------------------- red
    # Estado completo a partir de los parámetros.
    def net(p)
      nu = p['net_dims'][0]
      nv = p['net_dims'][1]
      pts = p['net']
      ws = p['weights'] || []
      [nu, nv, pts, (0...(nu * nv)).map { |i| (ws[i] || 1.0).to_f }]
    end

    def idx(nu, i, j)
      j * nu + i
    end

    # Los puntos de control se reparten en las abscisas de Greville (no
    # uniformes): así una red plana reproduce exactamente un mapa afín.
    def grev(n)
      (@grev ||= {})[n] ||= greville(n)
    end

    def bump(i, n)
      n <= 1 ? 0.0 : Math.sin(Math::PI * grev(n)[i])
    end

    # Red con los efectos procedurales (relajación, abombado y gravedad).
    def effective(p)
      nu, nv, pts, _w = net(p)
      q = pts.map { |c| c.map(&:to_f) }
      tension = p['tension'].to_f.clamp(0.0, 100.0)
      if tension > 0 && nu > 2 && nv > 2
        iters = (tension / 100.0 * 30).ceil
        a = 0.5 * [tension / 50.0, 1.0].min
        iters.times do
          nq = q.map(&:dup)
          (1...(nv - 1)).each do |j|
            (1...(nu - 1)).each do |i|
              av = [q[idx(nu, i - 1, j)], q[idx(nu, i + 1, j)], q[idx(nu, i, j - 1)], q[idx(nu, i, j + 1)]].transpose.map { |c| c.sum / 4.0 }
              nq[idx(nu, i, j)] = lerp(q[idx(nu, i, j)], av, a)
            end
          end
          q = nq
        end
      end
      infl = p['inflate'].to_f
      grav = p['gravity'].to_f
      return q if infl.abs < 1e-9 && grav.abs < 1e-9
      shape = p['inflate_shape'].to_s
      holes = (p['holes'] || [])
      # «gravity» e «inflate» son mm de desplazamiento de la SUPERFICIE en el
      # centro: se compensa que la superficie sólo recoge parte del de la red.
      ku = (0...nu).sum { |i| basis(nu, 0.5)[i] * bump(i, nu) }
      kv = (0...nv).sum { |j| basis(nv, 0.5)[j] * bump(j, nv) }
      k = ku * kv
      k = 1.0 if k < 0.05
      infl /= k
      grav /= k
      out = q.map(&:dup)
      (0...nv).each do |j|
        (0...nu).each do |i|
          bu = bump(i, nu)
          bv = bump(j, nv)
          f = case shape
              when 'plana' then [[(bu * bv) * 2.2, 1.0].min, 0.0].max
              when 'parabolica' then (4 * grev(nu)[i] * (1 - grev(nu)[i])) * (4 * grev(nv)[j] * (1 - grev(nv)[j]))
              else bu * bv
              end
          f *= hole_att(holes, grev(nu)[i], grev(nv)[j])
          next if f.abs < 1e-12
          o = out[idx(nu, i, j)]
          if infl.abs > 1e-9
            nrm = node_normal(q, nu, nv, i, j)
            o = add(o, mul(nrm, infl * f))
          end
          o = [o[0], o[1], o[2] - grav * f] if grav.abs > 1e-9
          out[idx(nu, i, j)] = o
        end
      end
      out
    end

    # Normal de la red en un nodo, orientada hacia +Z.
    def node_normal(q, nu, nv, i, j)
      i0 = [i - 1, 0].max
      i1 = [i + 1, nu - 1].min
      j0 = [j - 1, 0].max
      j1 = [j + 1, nv - 1].min
      du = sub(q[idx(nu, i1, j)], q[idx(nu, i0, j)])
      dv = sub(q[idx(nu, i, j1)], q[idx(nu, i, j0)])
      n = unit(cross(du, dv))
      n[2] < 0 ? mul(n, -1.0) : n
    end

    # Atenúa el efecto cerca de los huecos (su borde queda fijo).
    def hole_att(holes, u, v)
      f = 1.0
      holes.each do |h|
        c, r = hole_circle(h)
        d = Math.hypot(u - c[0], v - c[1])
        t = [[(d / (r * 1.6) - 0.0), 0.0].max, 1.0].min
        f *= t * t * (3 - 2 * t)
      end
      f
    end

    def hole_circle(h)
      pts = h['uv']
      cx = pts.sum { |q| q[0] } / pts.size
      cy = pts.sum { |q| q[1] } / pts.size
      r = pts.sum { |q| Math.hypot(q[0] - cx, q[1] - cy) } / pts.size
      [[cx, cy], [r, 1e-3].max]
    end

    # Punto de la superficie en (s, t) con una red ya procesada.
    def point_at(nu, nv, q, ws, s, t, bu = nil, bv = nil)
      bu ||= basis(nu, s)
      bv ||= basis(nv, t)
      x = y = z = den = 0.0
      (0...nv).each do |j|
        b2 = bv[j]
        next if b2.abs < 1e-14
        (0...nu).each do |i|
          b1 = bu[i]
          next if b1.abs < 1e-14
          r = b1 * b2 * ws[idx(nu, i, j)]
          c = q[idx(nu, i, j)]
          x += r * c[0]
          y += r * c[1]
          z += r * c[2]
          den += r
        end
      end
      den = 1.0 if den.abs < 1e-12
      [x / den, y / den, z / den]
    end

    def eval_point(p, s, t, q = nil)
      nu, nv, _pts, ws = net(p)
      q ||= effective(p)
      point_at(nu, nv, q, ws, s, t)
    end

    # Valores R_ij (base racional) en (s, t).
    def rational_basis(p, s, t)
      nu, nv, _pts, ws = net(p)
      bu = basis(nu, s)
      bv = basis(nv, t)
      r = Array.new(nu * nv, 0.0)
      den = 0.0
      (0...nv).each do |j|
        (0...nu).each do |i|
          v = bu[i] * bv[j] * ws[idx(nu, i, j)]
          r[idx(nu, i, j)] = v
          den += v
        end
      end
      den = 1.0 if den.abs < 1e-12
      r.map { |v| v / den }
    end

    # ------------------------------------------------------------- huecos
    # Anillo denso (Catmull-Rom cerrado) de un hueco: [[u, v, offset]]
    def ring_dense(h, sub = 4)
      uv = h['uv']
      off = h['off']
      n = uv.size
      out = []
      if h['smooth'] == false
        n.times do |k|
          a = uv[k]
          b = uv[(k + 1) % n]
          sub.times do |m|
            t = m / sub.to_f
            out << [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t, lerp(off[k], off[(k + 1) % n], t)]
          end
        end
        return out
      end
      n.times do |k|
        pts = (-1..2).map { |d| (k + d) % n }
        sub.times do |m|
          t = m / sub.to_f
          u = cr(pts.map { |i| uv[i][0] }, t)
          v = cr(pts.map { |i| uv[i][1] }, t)
          o = (0..2).map { |c| cr(pts.map { |i| off[i][c] }, t) }
          out << [u, v, o]
        end
      end
      out
    end

    def cr(a, t)
      t2 = t * t
      t3 = t2 * t
      0.5 * ((2 * a[1]) + (-a[0] + a[2]) * t + (2 * a[0] - 5 * a[1] + 4 * a[2] - a[3]) * t2 + (-a[0] + 3 * a[1] - 3 * a[2] + a[3]) * t3)
    end

    def inside_poly?(poly, u, v)
      c = false
      j = poly.size - 1
      poly.each_with_index do |a, i|
        b = poly[j]
        if ((a[1] > v) != (b[1] > v)) && (u < (b[0] - a[0]) * (v - a[1]) / (b[1] - a[1]) + a[0])
          c = !c
        end
        j = i
      end
      c
    end

    # Proyecta (u, v) radialmente al contorno del anillo. Devuelve [u, v, offset].
    def snap_to_ring(ring, c, u, v)
      dx = u - c[0]
      dy = v - c[1]
      best = nil
      ring.each_with_index do |a, i|
        b = ring[(i + 1) % ring.size]
        ex = b[0] - a[0]
        ey = b[1] - a[1]
        den = dx * ey - dy * ex
        next if den.abs < 1e-14
        ax = a[0] - c[0]
        ay = a[1] - c[1]
        tt = (ax * ey - ay * ex) / den
        ss = (ax * dy - ay * dx) / den
        next if tt < 0 || ss < -1e-9 || ss > 1 + 1e-9
        best = [tt, a, b, ss] if best.nil? || tt < best[0]
      end
      return [u, v, [0.0, 0.0, 0.0]] unless best
      _t, a, b, ss = best
      [a[0] + (b[0] - a[0]) * ss, a[1] + (b[1] - a[1]) * ss, lerp(a[2], b[2], ss)]
    end

    # Nodo de hueco en 3D.
    def ring_node(p, q, h, k)
      nu, nv, _pts, ws = net(p)
      u, v = h['uv'][k]
      add(point_at(nu, nv, q, ws, u, v), h['off'][k])
    end

    # Anillo n.º hi: -1 = contorno exterior (malla poligonal / circular), >= 0 = hueco.
    def ring_ref(p, hi)
      hi.to_i < 0 ? p['outer'] : p['holes'][hi]
    end

    # Punto del contorno más cercano (para recortar por fuera del contorno).
    def snap_nearest(ring, u, v)
      best = nil
      ring.each_with_index do |a, i|
        b = ring[(i + 1) % ring.size]
        ex = b[0] - a[0]
        ey = b[1] - a[1]
        l2 = ex * ex + ey * ey
        t = l2 < 1e-18 ? 0.0 : [[((u - a[0]) * ex + (v - a[1]) * ey) / l2, 0.0].max, 1.0].min
        px = a[0] + ex * t
        py = a[1] + ey * t
        d = (px - u)**2 + (py - v)**2
        best = [d, px, py, lerp(a[2], b[2], t)] if best.nil? || d < best[0]
      end
      [best[1], best[2], best[3]]
    end

    # Reajusta la red para que los nodos de un anillo pasen por los puntos dados.
    def fit_ring(p, hi, targets, passes = 8)
      h = ring_ref(p, hi)
      passes.times do
        h['uv'].each_with_index do |(u, v), k|
          cur = add(eval_point(p, u, v), h['off'][k])
          resid = sub(targets[k], cur)
          next if len(resid) < 0.01
          move_ring(p, hi, k, resid)
        end
      end
      p
    end

    # Marco plano de un polígono 3D: [origen, eje u, eje v, normal]
    def polygon_frame(pts)
      nx = ny = nz = 0.0
      pts.each_with_index do |a, i|
        b = pts[(i + 1) % pts.size]
        nx += (a[1] - b[1]) * (a[2] + b[2])
        ny += (a[2] - b[2]) * (a[0] + b[0])
        nz += (a[0] - b[0]) * (a[1] + b[1])
      end
      n = unit([nx, ny, nz])
      n = [0.0, 0.0, 1.0] if len([nx, ny, nz]) < 1e-9
      c = [pts.sum { |q| q[0] } / pts.size, pts.sum { |q| q[1] } / pts.size, pts.sum { |q| q[2] } / pts.size]
      if n[2].abs > 0.999
        n = [0.0, 0.0, 1.0]
        u = [1.0, 0.0, 0.0]
      else
        u = unit(cross([0.0, 0.0, 1.0], n))
      end
      v = unit(cross(n, u))
      [c, u, v, n]
    end

    # Marco del contorno y su caja (con un 3 % de margen): [c, u, v, n, s0, s1, t0, t1]
    def frame_bounds(outer)
      c, u, v, n = polygon_frame(outer)
      st = outer.map { |q| d = sub(q, c); [d[0] * u[0] + d[1] * u[1] + d[2] * u[2], d[0] * v[0] + d[1] * v[1] + d[2] * v[2]] }
      s0, s1 = st.map(&:first).minmax
      t0, t1 = st.map(&:last).minmax
      padu = [(s1 - s0) * 0.03, 1.0].max
      padv = [(t1 - t0) * 0.03, 1.0].max
      [c, u, v, n, s0 - padu, s1 + padu, t0 - padv, t1 + padv]
    end

    # Membrana ajustada por mínimos cuadrados a una malla existente.
    # loops: contornos 3D (el 1.º es el exterior; el resto, huecos) · samples: puntos 3D de la malla.
    def from_mesh(loops, samples, params)
      pr = from_loops(loops, params.merge('nu' => [[params['nu'].to_i, 8].max, 16].min, 'nv' => [[params['nv'].to_i, 8].max, 16].min), smooth: false, fit: false)
      c, u, v, n, s0, s1, t0, t1 = frame_bounds(loops[0])
      nu, nv = pr['net_dims']
      m = nu * nv
      nmat = Array.new(m) { Array.new(m, 0.0) }
      rhs = Array.new(m, 0.0)
      samples.each do |q|
        d = sub(q, c)
        a = d[0] * u[0] + d[1] * u[1] + d[2] * u[2]
        b = d[0] * v[0] + d[1] * v[1] + d[2] * v[2]
        h = d[0] * n[0] + d[1] * n[1] + d[2] * n[2]
        uu = (a - s0) / (s1 - s0)
        vv = (b - t0) / (t1 - t0)
        next if uu < 0 || uu > 1 || vv < 0 || vv > 1
        bu = basis(nu, uu)
        bv = basis(nv, vv)
        idxs = []
        (0...nv).each { |j| (0...nu).each { |i| w = bu[i] * bv[j]; idxs << [j * nu + i, w] if w > 1e-9 } }
        idxs.each do |i1, w1|
          rhs[i1] += w1 * h
          idxs.each { |i2, w2| nmat[i1][i2] += w1 * w2 }
        end
      end
      # regularización: suaviza donde no hay muestras
      tr = (0...m).sum { |i| nmat[i][i] } / m
      lam = [tr * 2e-3, 1e-6].max
      (0...nv).each do |j|
        (0...nu).each do |i|
          i1 = j * nu + i
          [[i + 1, j], [i, j + 1]].each do |ii, jj|
            next if ii >= nu || jj >= nv
            i2 = jj * nu + ii
            nmat[i1][i1] += lam
            nmat[i2][i2] += lam
            nmat[i1][i2] -= lam
            nmat[i2][i1] -= lam
          end
        end
      end
      (0...m).each { |i| nmat[i][i] += lam * 1e-3 }
      x = solve(nmat, rhs)
      pr['net'] = pr['net'].each_with_index.map { |q, k| [q[0] + n[0] * x[k], q[1] + n[1] * x[k], q[2] + n[2] * x[k]].map { |w| w.round(3) } }
      fit_ring(pr, -1, loops[0])
      loops.drop(1).each_with_index { |l, i| fit_ring(pr, i, l) }
      pr
    end

    # Datos de una membrana a partir de contornos 3D (mm, locales).
    # loops: [exterior, hueco, hueco…] · smooth: contorno exterior suave (círculo).
    def from_loops(loops, params, smooth: false, hole_smooth: [], fit: true)
      outer = loops[0]
      c, u, v, _n, s0, s1, t0, t1 = frame_bounds(outer)
      corner = ->(a, b) { [c[0] + u[0] * a + v[0] * b, c[1] + u[1] * a + v[1] * b, c[2] + u[2] * a + v[2] * b] }
      cs = [corner.call(s0, t0), corner.call(s1, t0), corner.call(s1, t1), corner.call(s0, t1)]
      pr = Presets.deep_copy(params)
      nu = [[pr['nu'].to_i, 3].max, 24].min
      nv = [[pr['nv'].to_i, 3].max, 24].min
      pr['nu'] = nu
      pr['nv'] = nv
      pr['net_dims'] = [nu, nv]
      pr['net'] = bilinear_net(cs, nu, nv).map { |q| q.map { |x| x.round(3) } }
      pr['weights'] = Array.new(nu * nv, 1.0)
      to_uv = lambda do |q|
        d = sub(q, c)
        a = d[0] * u[0] + d[1] * u[1] + d[2] * u[2]
        b = d[0] * v[0] + d[1] * v[1] + d[2] * v[2]
        [(a - s0) / (s1 - s0), (b - t0) / (t1 - t0)]
      end
      mk = ->(pts, sm) { { 'uv' => pts.map { |q| to_uv.call(q) }, 'off' => pts.map { [0.0, 0.0, 0.0] }, 'smooth' => sm } }
      pr['outer'] = mk.call(outer, smooth)
      pr['holes'] = loops.drop(1).each_with_index.map { |l, i| mk.call(l, hole_smooth[i] ? true : false) }
      # fuera del plano medio: la red se ajusta a las alturas del contorno
      if fit && outer.any? { |q| (sub(q, c)[0] * _n[0] + sub(q, c)[1] * _n[1] + sub(q, c)[2] * _n[2]).abs > 0.5 }
        pr['weights'] = Array.new(nu * nv, 1.0)
        fit_ring(pr, -1, outer)
      end
      pr
    end

    def create_from_mesh(ents, loops_pts, sample_pts, params)
      o = loops_pts[0][0]
      f = ->(q) { [Core.to_mm(q.x - o.x), Core.to_mm(q.y - o.y), Core.to_mm(q.z - o.z)] }
      g = ents.add_group
      g.transformation = Geom::Transformation.translation([o.x, o.y, o.z])
      pr = from_mesh(loops_pts.map { |l| l.map(&f) }, sample_pts.map(&f), params)
      Core.set_params(g, 'membrane', pr)
      g.layer = Wall.tag(TAG) if defined?(Wall) && Wall.respond_to?(:tag)
      build(g)
      g
    end

    # Crea un grupo desde contornos (coordenadas del contexto, pulgadas → mm).
    def create_from_loops(ents, loops_pts, params, smooth: false, hole_smooth: [])
      o = loops_pts[0][0]
      loc = loops_pts.map { |l| l.map { |q| [Core.to_mm(q.x - o.x), Core.to_mm(q.y - o.y), Core.to_mm(q.z - o.z)] } }
      g = ents.add_group
      g.transformation = Geom::Transformation.translation([o.x, o.y, o.z])
      pr = from_loops(loc, params, smooth: smooth, hole_smooth: hole_smooth)
      Core.set_params(g, 'membrane', pr)
      g.layer = Wall.tag(TAG) if defined?(Wall) && Wall.respond_to?(:tag)
      build(g)
      g
    end

    # Radio medio (mm) de un anillo: [rx_mm, ry_mm, centro uv]
    def ring_radius_mm(p, h)
      c, = hole_circle(h)
      lu, lv = extents(p)
      rx = h['uv'].sum { |q| (q[0] - c[0]).abs } / h['uv'].size
      ry = h['uv'].sum { |q| (q[1] - c[1]).abs } / h['uv'].size
      [(rx * lu * Math::PI / 2 + ry * lv * Math::PI / 2) / 2.0, c]
    end

    # Cambia el tamaño de un hueco al radio dado (mm). nil si no cabe.
    def scale_hole(p, hi, radius)
      h = p['holes'][hi]
      cur, c = ring_radius_mm(p, h)
      return nil if cur < 1e-6 || radius < 1.0
      f = radius / cur
      uv = h['uv'].map { |u, v| [c[0] + (u - c[0]) * f, c[1] + (v - c[1]) * f] }
      return nil if uv.any? { |a, b| a < 0.02 || a > 0.98 || b < 0.02 || b > 0.98 }
      return nil if p['outer'] && !uv.all? { |a, b| inside_poly?(ring_dense(p['outer'], 3), a, b) }
      h['uv'] = uv
      p
    end

    # Hueco circular nuevo centrado en (u, v); radio en mm.
    def new_hole(p, u, v, radius, n = 12)
      lu, lv = extents(p)
      ru = radius / [lu, 1.0].max
      rv = radius / [lv, 1.0].max
      uv = (0...n).map { |k| a = 2 * Math::PI * k / n; [u + ru * Math.cos(a), v + rv * Math.sin(a)] }
      return nil if uv.any? { |a, b| a < 0.02 || a > 0.98 || b < 0.02 || b > 0.98 }
      return nil if p['outer'] && !uv.all? { |a, b| inside_poly?(ring_dense(p['outer'], 3), a, b) }
      { 'uv' => uv, 'off' => uv.map { [0.0, 0.0, 0.0] } }
    end

    # Longitudes aproximadas de las isocurvas centrales (mm).
    def extents(p)
      nu, nv, _pts, ws = net(p)
      q = effective(p)
      a = (0..10).map { |k| point_at(nu, nv, q, ws, k / 10.0, 0.5) }
      b = (0..10).map { |k| point_at(nu, nv, q, ws, 0.5, k / 10.0) }
      [a.each_cons(2).sum { |x, y| len(sub(y, x)) }, b.each_cons(2).sum { |x, y| len(sub(y, x)) }]
    end

    # (x, y) en planta → (u, v) aproximado (búsqueda refinada).
    def uv_at(p, x, y)
      nu, nv, _pts, ws = net(p)
      q = effective(p)
      best = nil
      n = 24
      (0..n).each do |a|
        (0..n).each do |b|
          pt = point_at(nu, nv, q, ws, a / n.to_f, b / n.to_f)
          d = (pt[0] - x)**2 + (pt[1] - y)**2
          best = [d, a / n.to_f, b / n.to_f] if best.nil? || d < best[0]
        end
      end
      u = best[1]
      v = best[2]
      step = 1.0 / n
      8.times do
        cand = best
        (-1..1).each do |a|
          (-1..1).each do |b|
            uu = [[u + a * step, 0.0].max, 1.0].min
            vv = [[v + b * step, 0.0].max, 1.0].min
            pt = point_at(nu, nv, q, ws, uu, vv)
            d = (pt[0] - x)**2 + (pt[1] - y)**2
            cand = [d, uu, vv] if d < cand[0]
          end
        end
        best = cand
        u = best[1]
        v = best[2]
        step /= 2.0
      end
      [u, v]
    end

    # ------------------------------------------------------------- edición
    # Desplaza nodos de la red con caída suave (influencia en nº de nodos).
    def move_net(p, sel, vec)
      nu, nv, pts, _w = net(p)
      infl = p['influence'].to_f
      np = pts.map(&:dup)
      sel.each do |s|
        si = s % nu
        sj = s / nu
        (0...nv).each do |j|
          (0...nu).each do |i|
            d = Math.hypot(i - si, j - sj)
            f = d < 1e-9 ? 1.0 : [1.0 - d / (infl + 1.0), 0.0].max
            f = 0.0 if infl < 0.5 && d > 1e-9
            next if f <= 0
            c = np[idx(nu, i, j)]
            np[idx(nu, i, j)] = [c[0] + vec[0] * f, c[1] + vec[1] * f, c[2] + vec[2] * f]
          end
        end
      end
      p['net'] = np
      p
    end

    # Mueve un nodo de hueco: la red se ajusta (norma mínima) y el nodo la sigue.
    def move_ring(p, hi, k, vec)
      h = ring_ref(p, hi)
      u, v = h['uv'][k]
      r = rational_basis(p, u, v)
      s2 = r.sum { |a| a * a }
      return p if s2 < 1e-14
      nu, nv, pts, _w = net(p)
      p['net'] = (0...(nu * nv)).map { |m| a = r[m] / s2; c = pts[m]; [c[0] + vec[0] * a, c[1] + vec[1] * a, c[2] + vec[2] * a] }
      p
    end

    # Reajusta la red a otro número de puntos (interpolación en Greville).
    def refit(p, nu2, nv2)
      nu, nv, _pts, ws = net(p)
      return p if nu == nu2 && nv == nv2
      old = p['net'].map { |c| c.map(&:to_f) }
      gu = greville(nu2)
      gv = greville(nv2)
      tgt = Array.new(nu2 * nv2) { [0.0, 0.0, 0.0] }
      gv.each_with_index do |t, l|
        bv = basis(nv, t)
        gu.each_with_index { |s, k| tgt[l * nu2 + k] = point_at(nu, nv, old, ws, s, t, basis(nu, s), bv) }
      end
      au = gu.map { |s| basis(nu2, s) }
      av = gv.map { |t| basis(nv2, t) }
      out = Array.new(nu2 * nv2) { [0.0, 0.0, 0.0] }
      (0..2).each do |c|
        # resolver en u para cada fila
        tmp = Array.new(nu2 * nv2, 0.0)
        (0...nv2).each do |l|
          sol = solve(au, (0...nu2).map { |k| tgt[l * nu2 + k][c] })
          (0...nu2).each { |i| tmp[l * nu2 + i] = sol[i] }
        end
        (0...nu2).each do |i|
          sol = solve(av, (0...nv2).map { |l| tmp[l * nu2 + i] })
          (0...nv2).each { |j| out[j * nu2 + i][c] = sol[j] }
        end
      end
      p['net'] = out
      p['weights'] = Array.new(nu2 * nv2, 1.0)
      p['net_dims'] = [nu2, nv2]
      p['nu'] = nu2
      p['nv'] = nv2
      p
    end

    # Gauss con pivote parcial.
    def solve(a, b)
      n = b.size
      m = a.map(&:dup)
      x = b.dup
      n.times do |c|
        piv = (c...n).max_by { |r| m[r][c].abs }
        m[c], m[piv] = m[piv], m[c]
        x[c], x[piv] = x[piv], x[c]
        d = m[c][c]
        next if d.abs < 1e-14
        (c + 1...n).each do |r|
          f = m[r][c] / d
          next if f.zero?
          (c...n).each { |k| m[r][k] -= f * m[c][k] }
          x[r] -= f * x[c]
        end
      end
      (n - 1).downto(0) do |r|
        s = x[r]
        (r + 1...n).each { |k| s -= m[r][k] * x[k] }
        x[r] = m[r][r].abs < 1e-14 ? 0.0 : s / m[r][r]
      end
      x
    end

    # ------------------------------------------------------------- malla
    # Cuadrícula de puntos (con los huecos recortados). Devuelve
    # { pts: [[x,y,z]], idx: matriz de índices (nil = dentro de un hueco),
    #   inside: matriz de booleanos, ru, rv }
    def tessellate(p)
      nu, nv, _pts, ws = net(p)
      q = effective(p)
      ru = [[p['res_u'].to_i, 4].max, 120].min
      rv = [[p['res_v'].to_i, 4].max, 120].min
      bus = (0..ru).map { |a| basis(nu, a / ru.to_f) }
      bvs = (0..rv).map { |b| basis(nv, b / rv.to_f) }
      rings = (p['holes'] || []).map do |h|
        dense = ring_dense(h)
        c, = hole_circle(h)
        [dense, c]
      end
      outer = p['outer'] ? ring_dense(p['outer'], p['outer']['smooth'] == false ? 6 : 4) : nil
      grid = Array.new(rv + 1) { Array.new(ru + 1) }
      ins = Array.new(rv + 1) { Array.new(ru + 1, false) }
      uvg = Array.new(rv + 1) { Array.new(ru + 1) }
      (0..rv).each do |b|
        (0..ru).each do |a|
          s = a / ru.to_f
          t = b / rv.to_f
          pt = nil
          uvg[b][a] = [s, t]
          if outer && !inside_poly?(outer, s, t)
            ins[b][a] = true
            u2, v2, off = snap_nearest(outer, s, t)
            uvg[b][a] = [u2, v2]
            pt = add(point_at(nu, nv, q, ws, u2, v2), off)
          end
          unless pt
            rings.each do |dense, c|
              next unless inside_poly?(dense, s, t)
              ins[b][a] = true
              u2, v2, off = snap_to_ring(dense, c, s, t)
              uvg[b][a] = [u2, v2]
              pt = add(point_at(nu, nv, q, ws, u2, v2), off)
              break
            end
          end
          pt ||= point_at(nu, nv, q, ws, s, t, bus[a], bvs[b])
          grid[b][a] = pt
        end
      end
      { grid: grid, inside: ins, uv: uvg, ru: ru, rv: rv, q: q }
    end

    # Malla única (puntos sin duplicar y triángulos) de la superficie recortada.
    # Devuelve { pts: [[x,y,z]], uv: [[u,v]], tris: [[i,j,k, diag]] } o nil.
    def mesh_data(tess)
      grid = tess[:grid]
      uvg = tess[:uv]
      ins = tess[:inside]
      ru = tess[:ru]
      rv = tess[:rv]
      keys = {}
      pts = []
      uvs = []
      id = lambda do |b, a|
        q = grid[b][a]
        k = [(q[0] * 100).round, (q[1] * 100).round, (q[2] * 100).round]
        keys[k] ||= begin
          pts << q
          uvs << uvg[b][a]
          pts.size - 1
        end
      end
      tris = []
      (0...rv).each do |b|
        (0...ru).each do |a|
          next if ins[b][a] && ins[b][a + 1] && ins[b + 1][a] && ins[b + 1][a + 1]
          i00 = id.call(b, a)
          i10 = id.call(b, a + 1)
          i11 = id.call(b + 1, a + 1)
          i01 = id.call(b + 1, a)
          tris << [i00, i10, i11, [0, 2]] << [i00, i11, i01, [0, 1]]
        end
      end
      tris = tris.reject { |i, j, k, _| i == j || j == k || i == k }
      tris = tris.reject { |i, j, k, _| len(cross(sub(pts[j], pts[i]), sub(pts[k], pts[i]))) < 1e-6 }
      return nil if tris.empty?
      zsum = tris.sum { |i, j, k, _| cross(sub(pts[j], pts[i]), sub(pts[k], pts[i]))[2] }
      if zsum < 0
        tris = tris.map { |i, j, k, dg| [i, k, j, dg.map { |x| x.zero? ? 0 : 3 - x }] }
      end
      { pts: pts, uv: uvs, tris: tris }
    end

    # Añade la malla (puntos ya calculados) como caras suavizadas.
    # Textura que sigue la superficie: coordenadas UV a partir de los
    # parámetros (u, v) de la membrana, escaladas a la longitud real de la
    # superficie en cada dirección y al tamaño de la textura. Opción
    # «proyectada»: se deja la proyección plana de SketchUp.
    def tex_uvs(mesh, pidx, pts, tris, p, mat, uvs, reverse)
      return unless p['tex_map'].to_s != 'proyectada'
      return unless mat.respond_to?(:texture) && mat.texture && mesh.respond_to?(:set_uv)
      tw = mat.texture.width.to_f
      th = mat.texture.height.to_f
      return if tw <= 0 || th <= 0
      su = []; sv = []
      tris.each do |i, j, k, _|
        [[i, j], [j, k], [k, i]].each do |a, b|
          du = (uvs[b][0] - uvs[a][0]).abs
          dv = (uvs[b][1] - uvs[a][1]).abs
          l = Math.sqrt(sub(pts[b], pts[a]).sum { |c| c * c })
          su << l / du if du > 4 * dv && du > 1e-9
          sv << l / dv if dv > 4 * du && dv > 1e-9
        end
      end
      med = ->(a) { a.empty? ? nil : a.sort[a.size / 2] }
      lu = med.(su) || med.(sv) || 1000.0
      lv = med.(sv) || lu
      ang = p['tex_rotation'].to_f * Math::PI / 180.0
      ca = Math.cos(ang); sa = Math.sin(ang)
      pidx.each_with_index do |ix, n|
        x = uvs[n][0] * lu.mm / tw
        y = uvs[n][1] * lv.mm / th
        pt = Geom::Point3d.new(x * ca - y * sa, x * sa + y * ca, 1.0)
        mesh.set_uv(ix, pt, true)
        mesh.set_uv(ix, pt, false)
      end
    rescue StandardError
      nil
    end

    def add_tris(ents, pts, tris, p, mat, reverse = false, uvs = nil)
      pp = pts.map { |q| Geom::Point3d.new(q[0].mm, q[1].mm, q[2].mm) }
      tl = tris.map { |i, j, k, dg| reverse ? [[i, k, j], dg.map { |x| x.zero? ? 0 : 3 - x }] : [[i, j, k], dg] }
      unless defined?(Geom::PolygonMesh) && ents.respond_to?(:add_faces_from_mesh)
        tl.each do |t, _|
          f = ents.add_face(t.map { |x| pp[x] }) rescue nil
          next unless f
          f.material = mat
          f.back_material = mat if f.respond_to?(:back_material=)
        end
        return
      end
      mesh = Geom::PolygonMesh.new(pp.size, tl.size)
      pidx = pp.map { |q| mesh.add_point(q) }
      tex_uvs(mesh, pidx, pts, tris, p, mat, uvs, reverse) if uvs
      count = Hash.new(0)
      tl.each { |t, _| 3.times { |k| count[[t[k], t[(k + 1) % 3]].minmax] += 1 } }
      diag = {}
      tl.each { |t, dg| diag[[t[dg[0]], t[dg[1]]].minmax] = true }
      soft_all = !p['show_mesh']
      tl.each do |t, _|
        signed = (0..2).map do |k|
          e = [t[k], t[(k + 1) % 3]].minmax
          count[e] > 1 && (soft_all || diag[e]) ? -pidx[t[k]] : pidx[t[k]]
        end
        mesh.add_polygon(*signed)
      end
      flags = Geom::PolygonMesh::SOFTEN_BASED_ON_INDEX | Geom::PolygonMesh::SMOOTH_SOFT_EDGES
      ents.add_faces_from_mesh(mesh, flags, mat, mat)
    end

    # Superficie sin espesor.
    def build_mesh(ents, tess, p, mat)
      md = mesh_data(tess)
      return unless md
      add_tris(ents, md[:pts], md[:tris], p, mat, false, md[:uv])
    end

    # Normal analítica de la superficie en (u, v), continua y orientada.
    def surf_normal(p, q, u, v)
      nu, nv, _pts, ws = net(p)
      e = 2e-3
      u0 = [u - e, 0.0].max
      u1 = [u + e, 1.0].min
      v0 = [v - e, 0.0].max
      v1 = [v + e, 1.0].min
      du = sub(point_at(nu, nv, q, ws, u1, v), point_at(nu, nv, q, ws, u0, v))
      dv = sub(point_at(nu, nv, q, ws, u, v1), point_at(nu, nv, q, ws, u, v0))
      cross(du, dv)
    end

    # Sólido cerrado: cara superior + cara inferior desplazadas a lo largo de la
    # normal analítica y paredes de canto en TODOS los bordes libres de la malla
    # (contorno exterior y bordes de los huecos). side: centrado | abajo | arriba.
    def build_solid(ents, tess, p, mat, t, side)
      md = mesh_data(tess)
      return unless md
      pts = md[:pts]
      q = tess[:q]
      ns = md[:uv].map { |u, v| surf_normal(p, q, u, v) }
      # orientación global: la de la cara visible de la malla
      tri_n = md[:tris].inject([0.0, 0.0, 0.0]) { |a, (i, j, k, _)| add(a, cross(sub(pts[j], pts[i]), sub(pts[k], pts[i]))) }
      ns = ns.map do |n|
        d = n[0] * tri_n[0] + n[1] * tri_n[1] + n[2] * tri_n[2]
        unit(d < 0 ? mul(n, -1.0) : n)
      end
      d_top, d_bot = case side
                     when 'abajo' then [0.0, -t]
                     when 'arriba' then [t, 0.0]
                     else [t / 2.0, -t / 2.0]
                     end
      dirs = ns
      if p['thickness_mode'].to_s == 'vertical'
        # Cantos rectos: en los vértices del contorno se quita a la normal la
        # componente horizontal perpendicular al borde, así el canto queda en
        # el plano vertical que contiene el borde (sin inclinarse hacia fuera).
        # El interior sigue la normal: el espesor no se dispara en los pliegues.
        cnt0 = Hash.new(0)
        md[:tris].each { |i, j, k, _| [[i, j], [j, k], [k, i]].each { |e| cnt0[e.sort] += 1 } }
        nb = Hash.new { |h, k| h[k] = [] }
        cnt0.each { |(i, j), n| next unless n == 1; nb[i] << j; nb[j] << i }
        dirs = ns.each_with_index.map do |n, i|
          a, b = nb[i]
          next n unless a && b
          tg = sub(pts[b], pts[a])
          hl = Math.sqrt(tg[0]**2 + tg[1]**2)
          next n if hl < 1e-6
          m = [tg[1] / hl, -tg[0] / hl, 0.0]
          dm = n[0] * m[0] + n[1] * m[1]
          d = [n[0] - dm * m[0], n[1] - dm * m[1], n[2]]
          k = d[0] * n[0] + d[1] * n[1] + d[2] * n[2]
          k < 0.2 ? n : mul(d, [1.0 / k, 2.5].min)
        end
      end
      top = pts.each_with_index.map { |c, i| add(c, mul(dirs[i], d_top)) }
      bot = pts.each_with_index.map { |c, i| add(c, mul(dirs[i], d_bot)) }
      add_tris(ents, top, md[:tris], p, mat, false, md[:uv])
      add_tris(ents, bot, md[:tris], p, mat, true, md[:uv])
      cnt = Hash.new(0)
      md[:tris].each { |i, j, k, _| [[i, j], [j, k], [k, i]].each { |e| cnt[e.sort] += 1 } }
      edges = cnt.select { |_, n| n == 1 }.keys
      return if edges.empty?
      # paredes de canto como triángulos (los cuadriláteros alabeados no son planos)
      if defined?(Geom::PolygonMesh) && ents.respond_to?(:add_faces_from_mesh)
        # orientar las aristas del canto como en la cara superior
        dir_e = {}
        md[:tris].each { |i, j, k, _| [[i, j], [j, k], [k, i]].each { |e| dir_e[e.sort] = e } }
        edges = edges.map { |e| (dir_e[e] || e).reverse }  # recorrido opuesto al de la cara superior
        # aristas verticales lisas salvo en esquinas vivas del contorno
        nxt = {}; prv = {}
        edges.each { |i, j| nxt[i] = j; prv[j] = i }
        sharp = {}
        edges.each do |i, j|
          a = prv[i]
          next unless a
          d1 = unit(sub(pts[i], pts[a])); d2 = unit(sub(pts[j], pts[i]))
          sharp[i] = (d1[0] * d2[0] + d1[1] * d2[1] + d1[2] * d2[2]) < Math.cos(35 * Math::PI / 180)
        end
        smooth = !p['show_mesh']
        sm = Geom::PolygonMesh.new(pts.size * 2, edges.size * 2)
        ti = top.map { |c| sm.add_point(Geom::Point3d.new(c[0].mm, c[1].mm, c[2].mm)) }
        bi = bot.map { |c| sm.add_point(Geom::Point3d.new(c[0].mm, c[1].mm, c[2].mm)) }
        edges.each do |i, j|
          sj = smooth && !sharp[j]
          si = smooth && !sharp[i]
          # (ti_i→ti_j canto sup.) (ti_j→bi_j vertical) (bi_j→ti_i diagonal)
          sm.add_polygon(ti[i], sj ? -ti[j] : ti[j], -bi[j])
          # (ti_i→bi_j diagonal) (bi_j→bi_i canto inf.) (bi_i→ti_i vertical)
          sm.add_polygon(-ti[i], bi[j], si ? -bi[i] : bi[i])
        end
        flags = Geom::PolygonMesh::SOFTEN_BASED_ON_INDEX | Geom::PolygonMesh::SMOOTH_SOFT_EDGES
        ents.add_faces_from_mesh(sm, flags, mat, mat)
      else
        pt = ->(c) { Geom::Point3d.new(c[0].mm, c[1].mm, c[2].mm) }
        edges.each do |i, j|
          [[top[i], top[j], bot[j]], [top[i], bot[j], bot[i]]].each do |t3|
            f = ents.add_face(t3.map(&pt)) rescue nil
            next unless f
            f.material = mat
            f.back_material = mat if f.respond_to?(:back_material=)
          end
        end
      end
    end

    # ------------------------------------------------------------- bordes
    def edge_loops(p, tess)
      grid = tess[:grid]
      ru = tess[:ru]
      rv = tess[:rv]
      ins = tess[:inside]
      loops = []
      if p['outer']
        nu, nv, _pts, ws = net(p)
        q = tess[:q]
        dense = ring_dense(p['outer'], p['outer']['smooth'] == false ? 3 : 2)
        loops << dense.map { |u, v, o| add(point_at(nu, nv, q, ws, u, v), o) }
        if p['edge_holes']
          (p['holes'] || []).each { |h| loops << ring_dense(h, 2).map { |u, v, o| add(point_at(nu, nv, q, ws, u, v), o) } }
        end
        return loops
      end
      outer = []
      (0..ru).each { |a| outer << grid[0][a] }
      (1..rv).each { |b| outer << grid[b][ru] }
      (ru - 1).downto(0) { |a| outer << grid[rv][a] }
      (rv - 1).downto(1) { |b| outer << grid[b][0] }
      loops << outer
      if p['edge_holes']
        (p['holes'] || []).each do |h|
          dense = ring_dense(h, 2)
          nu, nv, _pts, ws = net(p)
          q = tess[:q]
          loops << dense.map { |u, v, o| add(point_at(nu, nv, q, ws, u, v), o) }
        end
      end
      _ = ins
      loops
    end

    def circle_profile(d, n = 10)
      (0...n).map { |k| a = 2 * Math::PI * k / n; [Math.cos(a) * d / 2.0, Math.sin(a) * d / 2.0] }
    end

    def rect_profile(w, h)
      [[-w / 2.0, -h / 2.0], [w / 2.0, -h / 2.0], [w / 2.0, h / 2.0], [-w / 2.0, h / 2.0]]
    end

    # Barre un perfil por el recorrido. u: dirección horizontal ⟂ tangente;
    # v: la otra ⟂ a ambas (≈ vertical).
    # Anillos del barrido (Point3d en pulgadas) a lo largo de pts.
    def pipe_rings(pts, prof, closed)
      n = pts.size
      (0...n).map do |i|
        a = closed ? pts[(i - 1) % n] : pts[[i - 1, 0].max]
        b = closed ? pts[(i + 1) % n] : pts[[i + 1, n - 1].min]
        tg = unit(sub(b, a))
        side = cross([0.0, 0.0, 1.0], tg)
        side = cross([1.0, 0.0, 0.0], tg) if len(side) < 1e-6
        side = unit(side)
        upv = unit(cross(tg, side))
        c = pts[i]
        prof.map do |u, v|
          Geom::Point3d.new((c[0] + side[0] * u + upv[0] * v).mm, (c[1] + side[1] * u + upv[1] * v).mm, (c[2] + side[2] * u + upv[2] * v).mm)
        end
      end
    end

    # Tubo como malla de triángulos (los cuadriláteros alabeados no son planos y
    # add_face los rechaza, dejando huecos en el barrido). Con `smooth` todo el
    # tubo se suaviza (cable); si no, sólo se suavizan los anillos y las esquinas
    # longitudinales quedan vivas (perfil rectangular).
    def pipe_mesh(ents, rings, closed, mat, smooth, caps)
      m = rings[0].size
      nr = rings.size
      segs = closed ? nr : nr - 1
      unless defined?(Geom::PolygonMesh) && ents.respond_to?(:add_faces_from_mesh)
        segs.times do |i|
          r0 = rings[i]
          r1 = rings[(i + 1) % nr]
          m.times do |j|
            k = (j + 1) % m
            [[r0[j], r0[k], r1[k]], [r0[j], r1[k], r1[j]]].each do |t|
              f = ents.add_face(t) rescue nil
              next unless f
              f.material = mat
              f.back_material = mat if f.respond_to?(:back_material=)
            end
          end
        end
        return
      end
      mesh = Geom::PolygonMesh.new(nr * m, segs * m * 2 + 2 * m)
      idx = rings.map { |r| r.map { |q| mesh.add_point(q) } }
      polys = []
      segs.times do |i|
        a = idx[i]
        b = idx[(i + 1) % nr]
        m.times do |j|
          k = (j + 1) % m
          # arista del anillo = a[j]-a[k] / b[j]-b[k]; longitudinal = a[j]-b[j]; diagonal = a[j]-b[k]
          polys << [[a[j], a[k], b[k]], :ring_ab] << [[a[j], b[k], b[j]], :diag]
        end
      end
      if caps
        [idx[0], idx[-1]].each { |r| (1..m - 2).each { |j| polys << [[r[0], r[j], r[j + 1]], :cap] } }
      end
      count = Hash.new(0)
      polys.each { |t, _| 3.times { |k| count[[t[k], t[(k + 1) % 3]].minmax] += 1 } }
      longit = {}
      segs.times do |i|
        m.times { |j| longit[[idx[i][j], idx[(i + 1) % nr][j]].minmax] = true }
      end
      polys.each do |t, _|
        signed = (0..2).map do |k|
          e = [t[k], t[(k + 1) % 3]].minmax
          soft = count[e] > 1 && (smooth || !longit[e])
          soft ? -t[k] : t[k]
        end
        mesh.add_polygon(*signed)
      end
      flags = Geom::PolygonMesh::SOFTEN_BASED_ON_INDEX | Geom::PolygonMesh::SMOOTH_SOFT_EDGES
      ents.add_faces_from_mesh(mesh, flags, mat, mat)
    end

    def sweep_closed_loop(ents, pts, prof, mat, name, smooth = true)
      n = pts.size
      return if n < 3
      g = ents.add_group
      g.name = ArqParam.t(name)
      pipe_mesh(g.entities, pipe_rings(pts, prof, true), true, mat, smooth, false)
      g
    end

    def sweep_open(ents, pts, prof, mat, name, smooth = true)
      n = pts.size
      return if n < 2
      g = ents.add_group
      g.name = ArqParam.t(name)
      pipe_mesh(g.entities, pipe_rings(pts, prof, false), false, mat, smooth, true)
      g
    end

    def build_edges(ents, p, tess)
      kind = p['edge_profile'].to_s
      return if kind == 'ninguno' || kind.empty?
      size = [p['edge_size'].to_f, 5.0].max
      prof = kind == 'rectangular' ? rect_profile(size, [p['edge_height'].to_f, 5.0].max) : circle_profile(size)
      mat = Core.material('Membrana borde', p['edge_color'])
      g = ents.add_group
      g.name = ArqParam.t('Bordes de membrana')
      loops = edge_loops(p, tess)
      grid = tess[:grid]
      ru = tess[:ru]
      rv = tess[:rv]
      # exterior: cuatro lados (abiertos) para no deformar las esquinas
      sides = [
        (0..ru).map { |a| grid[0][a] },
        (0..rv).map { |b| grid[b][ru] },
        (0..ru).map { |a| grid[rv][ru - a] },
        (0..rv).map { |b| grid[rv - b][0] }
      ]
      if p['outer']
        sweep_closed_loop(g.entities, loops[0], prof, mat, 'Borde exterior', kind != 'rectangular')
      else
        sides.each_with_index { |s, i| sweep_open(g.entities, s, prof, mat, "Borde #{i + 1}", kind != 'rectangular') }
      end
      loops.drop(1).each_with_index { |l, i| sweep_closed_loop(g.entities, l, prof, mat, "Borde de hueco #{i + 1}", kind != 'rectangular') }
    end

    # ------------------------------------------------------------- construcción
    def normalize_params(g, p)
      changed = false
      if p['net'].nil? || p['net'].empty?
        return false
      end
      unless p['net_dims'].is_a?(Array) && p['net_dims'].size == 2 && p['net'].size == p['net_dims'][0] * p['net_dims'][1]
        p['net_dims'] = [p['nu'].to_i, p['nv'].to_i]
        changed = true
      end
      nu = [[p['nu'].to_i, 2].max, 24].min
      nv = [[p['nv'].to_i, 2].max, 24].min
      if p['net_dims'] != [nu, nv]
        refit(p, nu, nv)
        changed = true
      end
      p['weights'] = Array.new(nu * nv, 1.0) if !p['weights'].is_a?(Array) || p['weights'].size != nu * nv
      changed
    end

    def build(g)
      Core.ensure_unique(g)
      p = Presets.complete('membrane', Core.params(g))
      normalize_params(g, p)
      Core.set_params(g, 'membrane', p)
      g.entities.clear!
      return if p['net'].nil? || p['net'].empty?
      mat = Core.material(p['material_name'].to_s.empty? ? 'Membrana' : p['material_name'], p['color'], p['alpha'].to_f.clamp(0.05, 1.0))
      tess = tessellate(p)
      t = p['thickness'].to_f
      if t > 0.01
        build_solid(g.entities, tess, p, mat, t, p['thickness_side'].to_s)
      else
        build_mesh(g.entities, tess, p, mat)
      end
      build_edges(g.entities, p, tess)
      g.name = ArqParam.t("Membrana NURBS #{p['net_dims'][0]}x#{p['net_dims'][1]}")
      g
    end

    # Red inicial por interpolación bilineal de 4 esquinas (puntos mm locales).
    def bilinear_net(c, nu, nv)
      gu = greville(nu)
      gv = greville(nv)
      (0...nv).flat_map do |j|
        t = gv[j]
        (0...nu).map do |i|
          s = gu[i]
          lerp(lerp(c[0], c[1], s), lerp(c[3], c[2], s), t)
        end
      end
    end

    # corners: 4 Point3d (mundo, pulgadas). Crea el grupo.
    def create(ents, corners, params)
      o = corners[0]
      g = ents.add_group
      g.transformation = Geom::Transformation.translation([o.x, o.y, o.z])
      pr = Presets.deep_copy(params)
      nu = [[pr['nu'].to_i, 3].max, 24].min
      nv = [[pr['nv'].to_i, 3].max, 24].min
      loc = corners.map { |q| [Core.to_mm(q.x - o.x), Core.to_mm(q.y - o.y), Core.to_mm(q.z - o.z)] }
      pr['nu'] = nu
      pr['nv'] = nv
      pr['net_dims'] = [nu, nv]
      pr['net'] = bilinear_net(loc, nu, nv).map { |c| c.map { |v| v.round(3) } }
      pr['weights'] = Array.new(nu * nv, 1.0)
      pr['holes'] = []
      Core.set_params(g, 'membrane', pr)
      g.layer = Wall.tag(TAG) if defined?(Wall) && Wall.respond_to?(:tag)
      build(g)
      g
    end
  end
end
