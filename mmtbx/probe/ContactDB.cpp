// Licensed under the Apache 2 license
// you may not use this file except in compliance with the License.
// You may obtain a copy of the License at
//
//     http://www.apache.org/licenses/LICENSE-2.0
//
// Unless required by applicable law or agreed to in writing, software
// distributed under the License is distributed on an "AS IS" BASIS,
// WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
// See the License for the specific language governing permissions and
// limitations under the License.

#include "ContactDB.h"
#include <boost/python.hpp>
#include <boost/python/stl_iterator.hpp>
#include <scitbx/constants.h>
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace molprobity {
  namespace probe {

    using iotbx::pdb::hierarchy::atom;
    namespace af = scitbx::af;

    namespace {
      bool by_iseq(atom const& a, atom const& b) { return a.data->i_seq < b.data->i_seq; }

      bool contains(std::vector<atom> const& v, unsigned i_seq) {
        for (size_t k = 0; k < v.size(); k++) { if (v[k].data->i_seq == i_seq) { return true; } }
        return false;
      }

      // Bonds as ContactDB::set_bonds() stores them, indexed by i_seq.
      struct TableNeighbors {
        std::vector<int> const& offsets;
        std::vector<atom> const& targets;
        TableNeighbors(std::vector<int> const& o, std::vector<atom> const& t) : offsets(o), targets(t) {}
        void operator()(atom const& x, std::vector<atom>& out) const {
          unsigned s = x.data->i_seq;
          if (s + 1 >= offsets.size()) { throw std::out_of_range("ContactDB: bond offsets too short"); }
          out.insert(out.end(), targets.begin() + offsets[s], targets.begin() + offsets[s + 1]);
        }
      };

      struct TableCompatible {
        std::vector<int> const& altloc;
        explicit TableCompatible(std::vector<int> const& a) : altloc(a) {}
        bool operator()(atom const& a, atom const& b) const {
          if (a.data->i_seq >= altloc.size() || b.data->i_seq >= altloc.size()) {
            throw std::out_of_range("ContactDB: atom i_seq beyond per-atom arrays");
          }
          int x = altloc[a.data->i_seq], y = altloc[b.data->i_seq];
          return x == 0 || y == 0 || x == y;
        }
      };

      struct MappingNeighbors {
        boost::python::object const& lists;
        explicit MappingNeighbors(boost::python::object const& l) : lists(l) {}
        void operator()(atom const& x, std::vector<atom>& out) const {
          boost::python::object nbrs = lists[boost::python::object(x)];
          out.insert(out.end(), boost::python::stl_input_iterator<atom>(nbrs),
                     boost::python::stl_input_iterator<atom>());
        }
      };

      // Is offset x from the source centre trimmed by an excluded atom? On the source sphere,
      // x is inside excluded atom k exactly when x.n[k] > h[k] (see deepest_direction()).
      bool trimmed(Point const& x, std::vector<Point> const& n, std::vector<double> const& h) {
        for (size_t k = 0; k < n.size(); k++) { if (x * n[k] > h[k]) { return true; } }
        return false;
      }

      // Unit vector at angle theta from u, turned phi about it from e1 toward e2.
      Point ray(Point const& u, Point const& e1, Point const& e2, double phi, double theta) {
        return u * std::cos(theta) + (e1 * std::cos(phi) + e2 * std::sin(phi)) * std::sin(theta);
      }

      // Helpers.compatibleConformations
      struct AltlocCompatible {
        static bool blank(atom const& a) {
          boost::shared_ptr<iotbx::pdb::hierarchy::atom_group_data> p = a.parent_ptr();
          return !p || p->altloc.empty() || p->altloc == " ";
        }
        bool operator()(atom const& a, atom const& b) const {
          return blank(a) || blank(b) || a.parent_ptr()->altloc == b.parent_ptr()->altloc;
        }
      };
    }

    boost::python::list getAtomsWithinNBonds(atom const& a, boost::python::object const& bondedNeighborLists,
                                             ExtraAtomInfoMap const& info, double probeRad, int N,
                                             double nonHydrogenN)
    {
      std::vector<atom> found = atomsWithinNBonds(a, MappingNeighbors(bondedNeighborLists),
                                                  AltlocCompatible(), info, probeRad, N, nonHydrogenN);
      boost::python::list ret;
      for (size_t i = 0; i < found.size(); i++) { ret.append(found[i]); }
      return ret;
    }

    ContactDB::ContactDB(ExtraAtomInfoMap const& info, DotScorer const& scorer, SpatialQuery& grid,
                         SpatialQuery& phantoms, DotSphereCache const& dotCache)
      : m_info(info), m_scorer(scorer), m_grid(&grid), m_phantoms(&phantoms), m_dotCache(dotCache)
      , m_probeRadius(0.25), m_maxRadius(0), m_minOccupancy(0), m_overlapScale(0.5)
      , m_excludedBondChainLength(4), m_includeMainchainMainchain(true), m_includeWaterWater(false)
      , m_separateWorseClashes(false), m_reportHBonds(true), m_reportClashes(true)
      , m_reportVdws(true), m_onlyBadClashes(false), m_keepDots(false), m_orientedDots(false)
    {}

    void ContactDB::set_atom_data(af::shared<int> flags, af::shared<int> model, af::shared<int> chain,
                                  af::shared<int> atomGroup, af::shared<int> altloc)
    {
      m_flags.assign(flags.begin(), flags.end());
      m_model.assign(model.begin(), model.end());
      m_chain.assign(chain.begin(), chain.end());
      m_group.assign(atomGroup.begin(), atomGroup.end());
      m_altloc.assign(altloc.begin(), altloc.end());
    }

    void ContactDB::set_bonds(af::shared<int> offsets, af::shared<atom> targets)
    {
      m_bondOffsets.assign(offsets.begin(), offsets.end());
      m_bondTargets.assign(targets.begin(), targets.end());
    }

    void ContactDB::set_params(double probeRadius, double maxRadius, double minOccupancy,
                               int excludedBondChainLength, bool includeMainchainMainchain,
                               bool includeWaterWater, double overlapScale, bool separateWorseClashes,
                               bool reportHBonds, bool reportClashes, bool reportVdws, bool onlyBadClashes)
    {
      m_probeRadius = probeRadius; m_maxRadius = maxRadius; m_minOccupancy = minOccupancy;
      m_excludedBondChainLength = excludedBondChainLength;
      m_includeMainchainMainchain = includeMainchainMainchain; m_includeWaterWater = includeWaterWater;
      m_overlapScale = overlapScale; m_separateWorseClashes = separateWorseClashes;
      m_reportHBonds = reportHBonds; m_reportClashes = reportClashes; m_reportVdws = reportVdws;
      m_onlyBadClashes = onlyBadClashes;
    }

    void ContactDB::build(af::shared<atom> sources)
    {
      m_sources.assign(sources.begin(), sources.end());
      m_records.assign(m_sources.size(), std::vector<PairRecord>());
      m_dots.clear();
      for (size_t i = 0; i < m_sources.size(); i++) {
        score_atom(m_sources[i], m_records[i]);
      }
    }

    boost::python::tuple ContactDB::pairs() const
    {
      af::shared<int> src, cause, counts;
      af::shared<double> gap, bumpGap, typeGap;
      af::shared<bool> hasBump;
      af::shared<Point> bumpLoc;
      for (size_t i = 0; i < m_sources.size(); i++) {
        for (size_t j = 0; j < m_records[i].size(); j++) {
          PairRecord const& r = m_records[i][j];
          src.push_back(static_cast<int>(idx(m_sources[i])));
          cause.push_back(static_cast<int>(r.cause));
          gap.push_back(r.minGap);
          for (int t = 0; t < N_TYPES; t++) {
            counts.push_back(static_cast<int>(r.counts[t]));
            typeGap.push_back(r.typeMinGap[t]);
          }
          hasBump.push_back(r.hasBump);
          bumpGap.push_back(r.bumpGap);
          bumpLoc.push_back(r.bumpLoc);
        }
      }
      return boost::python::make_tuple(src, cause, gap, counts, hasBump, bumpGap, bumpLoc, typeGap);
    }

    boost::python::tuple ContactDB::dots() const
    {
      af::shared<int> src, cause, itype, overlapType;
      af::shared<double> gap;
      af::shared<Point> loc, spike;
      std::string ptmaster;
      ptmaster.reserve(m_dots.size());
      for (size_t i = 0; i < m_dots.size(); i++) {
        DotRecord const& d = m_dots[i];
        src.push_back(static_cast<int>(d.src));
        cause.push_back(static_cast<int>(d.cause));
        itype.push_back(d.itype);
        overlapType.push_back(d.overlapType);
        gap.push_back(d.gap);
        loc.push_back(d.loc);
        spike.push_back(d.spike);
        ptmaster.push_back(d.ptmaster);
      }
      return boost::python::make_tuple(src, cause, itype, overlapType, gap, loc, spike, ptmaster);
    }

    void ContactDB::keep_dot(unsigned si, int sf, unsigned ci, Point const& sXYZ, double srcVdw,
                             int itype, DotScorer::CheckDotResult const& res)
    {
      // Main/side chain class of the pair, then the dot and spike-end locations.
      int cf = m_flags[ci];
      bool srcMC = sf & MAINCHAIN, srcSC = sf & SIDECHAIN, causeMC = cf & MAINCHAIN,
           causeSC = cf & SIDECHAIN, noHet = !(sf & HET) && !(cf & HET);
      char ptmaster = ' ';
      if (srcMC && causeMC) { if (noHet) { ptmaster = 'M'; } }
      else if (srcSC && causeSC) { if (noHet) { ptmaster = 'S'; } }
      else if ((srcMC && causeSC) || (srcSC && causeMC)) { if (noHet) { ptmaster = 'P'; } }
      else { ptmaster = 'O'; }

      Point const& d = res.dotOffset;
      DotRecord rec;
      rec.src = si; rec.cause = ci; rec.itype = itype;
      rec.overlapType = res.overlapType; rec.ptmaster = ptmaster; rec.gap = res.gap;
      rec.loc = Point(sXYZ[0] + d[0], sXYZ[1] + d[1], sXYZ[2] + d[2]);
      double dvLen = std::sqrt(d[0]*d[0] + d[1]*d[1] + d[2]*d[2]);
      if (dvLen > 0) {
        double spikeScale = (srcVdw - res.overlap) / dvLen;
        rec.spike = Point(sXYZ[0] + d[0]*spikeScale, sXYZ[1] + d[1]*spikeScale, sXYZ[2] + d[2]*spikeScale);
      } else {
        rec.spike = rec.loc;
      }
      m_dots.push_back(rec);
    }

    unsigned ContactDB::idx(atom const& a) const
    {
      unsigned i = a.data->i_seq;
      if (i >= m_flags.size()) { throw std::out_of_range("ContactDB: atom i_seq beyond per-atom arrays"); }
      return i;
    }

    bool ContactDB::compatible(atom const& a, atom const& b) const
    {
      return TableCompatible(m_altloc)(a, b);
    }

    std::vector<atom> ContactDB::excluded_for(atom const& a, unsigned N, unsigned nonHydrogenN) const
    {
      return atomsWithinNBonds(a, TableNeighbors(m_bondOffsets, m_bondTargets), TableCompatible(m_altloc),
                               m_info, m_probeRadius, static_cast<int>(N), nonHydrogenN);
    }

    void ContactDB::score_atom(atom const& src, std::vector<PairRecord>& out)
    {
      unsigned si = idx(src);
      int sf = m_flags[si];
      if ((sf & IGNORE) || src.data->occ < m_minOccupancy) { return; }
      af::shared<atom> nearby = m_grid->neighbors(src.data->xyz, 0.00001, m_maxRadius);
      double srcVdw = m_info.getMappingFor(src).getVdwRadius();
      Point const& sXYZ = src.data->xyz;

      std::vector<atom> atomSet;
      for (size_t k = 0; k < nearby.size(); k++) {
        atom const& n = nearby[k];
        unsigned ni = idx(n);
        int nf = m_flags[ni];
        Point const& nXYZ = n.data->xyz;
        double dx = nXYZ[0] - sXYZ[0], dy = nXYZ[1] - sXYZ[1], dz = nXYZ[2] - sXYZ[2];
        double d_sq = dx*dx + dy*dy + dz*dz;
        double cutoff = m_info.getMappingFor(n).getVdwRadius() + srcVdw + 2 * m_probeRadius;
        if (!(d_sq <= cutoff * cutoff)) { continue; }
        if (!m_includeMainchainMainchain && (sf & MAINCHAIN) && (nf & MAINCHAIN)
            && !((sf & HET) || (nf & HET)) && m_chain[si] == m_chain[ni]) { continue; }
        if (nf & IGNORE) { continue; }
        else if (n.data->occ < m_minOccupancy) { continue; }
        else if ((sf & WATER) && (nf & WATER)) {
          if (!m_includeWaterWater) { continue; }
          else if (m_group[si] == m_group[ni]) { continue; }
        }
        else if (!compatible(src, n)) { continue; }
        else if (m_model[si] != m_model[ni]) { continue; }
        atomSet.push_back(n);
      }
      if (atomSet.empty()) { return; }

      std::vector<atom> excluded = excluded_for(src, m_excludedBondChainLength, 3);
      if (m_info.getMappingFor(src).getIsDummyHydrogen()) {
        af::shared<atom> nearbyPhantoms = m_phantoms->neighbors(src.data->xyz, 0.00001, m_maxRadius);
        for (size_t k = 0; k < atomSet.size(); k++) {
          if (!m_info.getMappingFor(atomSet[k]).getIsAcceptor()) { excluded.push_back(atomSet[k]); }
        }
        excluded.insert(excluded.end(), nearbyPhantoms.begin(), nearbyPhantoms.end());
      }

      std::sort(atomSet.begin(), atomSet.end(), by_iseq);
      af::shared<atom> interacting, exclude;
      for (size_t k = 0; k < excluded.size(); k++) { exclude.push_back(excluded[k]); }
      for (size_t k = 0; k < atomSet.size(); k++) {
        if (contains(excluded, atomSet[k].data->i_seq)) { continue; }
        if (!interacting.empty() && interacting.back().data->i_seq == atomSet[k].data->i_seq) { continue; }
        interacting.push_back(atomSet[k]);
      }

      af::shared<DotScorer::CheckDotResult> results = m_orientedDots
        ? oriented_dots(src, srcVdw, interacting, exclude)
        : m_scorer.check_dots(src, m_dotCache.get_sphere(srcVdw).dots(), m_probeRadius, interacting,
                              exclude, m_overlapScale);
      bool srcWild = m_altloc[si] == 0;
      for (size_t k = 0; k < results.size(); k++) {
        DotScorer::CheckDotResult const& res = results[k];
        unsigned ci = idx(res.cause);
        if (!(m_flags[ci] & TARGET)) { continue; }
        if (res.overlapType != DotScorer::HydrogenBond) {
          if (srcWild || m_altloc[ci] == 0) {
            if (src.data->occ + res.cause.data->occ <= 1) { continue; }
          }
        }
        DotScorer::InteractionType itype = m_scorer.interaction_type(res.overlapType, res.gap, m_separateWorseClashes);
        if (itype == DotScorer::Invalid) { continue; }
        bool show;
        if (!m_onlyBadClashes) {
          show = (m_reportHBonds && res.overlapType == DotScorer::HydrogenBond)
              || (m_reportClashes && res.overlapType == DotScorer::Clash)
              || (m_reportVdws && res.overlapType == DotScorer::NoOverlap);
        } else {
          show = m_reportClashes && (itype == DotScorer::Bump || itype == DotScorer::BadBump);
        }
        if (!show) { continue; }
        if (m_keepDots) { keep_dot(si, sf, ci, sXYZ, srcVdw, itype, res); }
        PairRecord* rec = 0;
        for (size_t r = 0; r < out.size(); r++) {
          if (out[r].cause == ci) { rec = &out[r]; break; }
        }
        if (!rec) {
          PairRecord fresh;
          fresh.cause = ci; fresh.minGap = 1e9; fresh.hasBump = false; fresh.bumpGap = 1e9;
          std::fill(fresh.counts, fresh.counts + N_TYPES, 0u);
          std::fill(fresh.typeMinGap, fresh.typeMinGap + N_TYPES, 1e9);
          out.push_back(fresh);
          rec = &out.back();
        }
        rec->counts[itype]++;
        if (res.gap < rec->minGap) { rec->minGap = res.gap; }
        if (res.gap < rec->typeMinGap[itype]) { rec->typeMinGap[itype] = res.gap; }
        if (itype == DotScorer::Bump && (!rec->hasBump || res.gap < rec->bumpGap)) {
          rec->hasBump = true;
          rec->bumpGap = res.gap;
          // Placed as keep_dot() places dots.
          rec->bumpLoc = Point(sXYZ[0] + res.dotOffset[0], sXYZ[1] + res.dotOffset[1],
                               sXYZ[2] + res.dotOffset[2]);
        }
      }
    }

    Point ContactDB::deepest_direction(Point const& s, double rs, Point const& b,
                                       af::shared<atom> const& exclude) const
    {
      // Unit vector from s to the point of its sphere nearest b that no excluded atom trims.
      // Untrimmed, that is the point facing b. Otherwise it lies on the edge of the trimmed
      // region: the point nearest b on one trim circle, or a corner where two circles meet.
      Point toB = b - s;
      Point u = toB.normalize();
      std::vector<Point> n;
      std::vector<double> h;
      for (size_t k = 0; k < exclude.size(); k++) {
        Point v = exclude[k].data->xyz - s;
        double d = v.length();
        if (d == 0) { continue; }
        double re = m_info.getMappingFor(exclude[k]).getVdwRadius();
        n.push_back(v / d);
        h.push_back((rs*rs + d*d - re*re) / (2 * d));
      }
      if (!trimmed(u * rs, n, h)) { return u; }

      // Candidates are moved this far (A) off the circles they sit on, so rounding in
      // check_dot() cannot trim the dot placed there.
      const double nudge = 1e-7;
      bool found = false;
      Point best = u;
      double bestDist = 0;
      for (size_t j = 0; j < n.size(); j++) {
        if (std::fabs(h[j]) >= rs) { continue; }
        double rho = std::sqrt(rs*rs - h[j]*h[j]);
        Point w = toB - n[j] * (toB * n[j]);
        double wl = w.length();
        if (wl == 0) { continue; }   // every point of the circle is equally near; corners cover it
        Point x = (n[j] * h[j] + w * (rho / wl) - n[j] * nudge).normalize() * rs;
        if (trimmed(x, n, h)) { continue; }
        double dist = (toB - x).length_sq();
        if (!found || dist < bestDist) { found = true; best = x; bestDist = dist; }
      }
      for (size_t j = 0; j < n.size(); j++) {
        for (size_t k = j + 1; k < n.size(); k++) {
          double c = n[j] * n[k], det = 1 - c*c;
          if (det < 1e-12) { continue; }
          double a = (h[j] - c*h[k]) / det, bb = (h[k] - c*h[j]) / det;
          Point p0 = n[j] * a + n[k] * bb;
          double rem = rs*rs - p0.length_sq();
          if (rem < 0) { continue; }
          Point m = n[j].cross(n[k]) * std::sqrt(rem / det);
          for (int sign = -1; sign <= 1; sign += 2) {
            // Step off both circles along the sphere, each circle's normal projected onto the
            // tangent plane; stepping along -(n[j] + n[k]) can land inside one of the caps.
            Point c0 = p0 + m * double(sign);
            Point g = Point(0, 0, 0);
            for (int e = 0; e < 2; e++) {
              Point const& ne = e ? n[k] : n[j];
              Point t = ne - c0 * ((c0 * ne) / (rs*rs));
              if (t.length_sq() > 1e-24) { g += t.normalize(); }
            }
            Point x = (c0 - g * nudge).normalize() * rs;
            if (trimmed(x, n, h)) { continue; }
            double dist = (toB - x).length_sq();
            if (!found || dist < bestDist) { found = true; best = x; bestDist = dist; }
          }
        }
      }
      return found ? best.normalize() : u;
    }

    Point ContactDB::roll_axis(Point const& s, Point const& axis, atom const& b,
                               af::shared<atom> const& interacting, af::shared<atom> const& exclude) const
    {
      // A unit vector across axis set by the first other nearby atom off the axis's line, so
      // a layout turned to it depends only on the atoms' relative positions.
      Point ref(0, 0, 0);
      for (int list = 0; list < 2 && ref.length_sq() == 0; list++) {
        af::shared<atom> const& atoms = list ? exclude : interacting;
        for (size_t k = 0; k < atoms.size(); k++) {
          if (atoms[k].data == b.data) { continue; }
          Point v = atoms[k].data->xyz - s;
          double l = v.length();
          if (l == 0) { continue; }
          if (std::fabs((v / l) * axis) < 0.98) { ref = v / l; break; }
        }
      }
      if (ref.length_sq() == 0) { ref = (std::fabs(axis[0]) < 0.9) ? Point(1, 0, 0) : Point(0, 1, 0); }
      return (ref - axis * (ref * axis)).normalize();
    }

    bool ContactDB::caused_by(atom const& src, Point const& off, atom const& b,
                              af::shared<atom> const& interacting, af::shared<atom> const& exclude,
                              DotScorer::CheckDotResult& res)
    {
      res = m_scorer.check_dot(src, off, m_probeRadius, interacting, exclude, m_overlapScale);
      if (res.overlapType == DotScorer::Ignore) { return false; }
      if (res.overlapType == DotScorer::NoOverlap && res.annular) { return false; }
      return res.cause.data == b.data;
    }

    double ContactDB::first_angle(atom const& src, double rs, Point const& u, Point const& e1,
                                  Point const& e2, double phi, double step, double maxAngle,
                                  atom const& b, af::shared<atom> const& interacting,
                                  af::shared<atom> const& exclude)
    {
      // Smallest angle from u along ray phi at which b causes the dot, to 1e-6 radians, or a
      // value past maxAngle if there is none.
      DotScorer::CheckDotResult res;
      double lo = 0;
      for (double t = step; t <= maxAngle + step; t += step) {
        if (caused_by(src, ray(u, e1, e2, phi, t) * rs, b, interacting, exclude, res)) {
          double hi = t;
          while (hi - lo > 1e-6) {
            double mid = 0.5 * (lo + hi);
            if (caused_by(src, ray(u, e1, e2, phi, mid) * rs, b, interacting, exclude, res)) { hi = mid; }
            else { lo = mid; }
          }
          return hi;
        }
        lo = t;
      }
      return maxAngle + 1;
    }

    bool ContactDB::search_pole(atom const& src, double rs, Point const& u, atom const& b,
                                double maxAngle, af::shared<atom> const& interacting,
                                af::shared<atom> const& exclude, Point& pole)
    {
      // The gap to b depends only on the angle from u, so the deepest dot b causes is the one
      // nearest u: take the best of a fan of rays, then golden-section search around it.
      Point e1 = roll_axis(src.data->xyz, u, b, interacting, exclude);
      Point e2 = u.cross(e1);
      double step = 0.25 / std::sqrt(m_dotCache.density()) / rs;   // a quarter dot spacing
      const int nRays = 32;
      double width = 2 * scitbx::constants::pi / nRays;
      double best = maxAngle + 1, bestPhi = 0;
      for (int r = 0; r < nRays; r++) {
        double t = first_angle(src, rs, u, e1, e2, r * width, step, maxAngle, b, interacting, exclude);
        if (t < best) { best = t; bestPhi = r * width; }
      }
      if (best > maxAngle) { return false; }

      const double g = 0.5 * (std::sqrt(5.0) - 1);
      double a = bestPhi - width, c = bestPhi + width;
      double x1 = c - g * (c - a), x2 = a + g * (c - a);
      double f1 = first_angle(src, rs, u, e1, e2, x1, step, maxAngle, b, interacting, exclude);
      double f2 = first_angle(src, rs, u, e1, e2, x2, step, maxAngle, b, interacting, exclude);
      for (int it = 0; it < 16; it++) {
        if (f1 < best) { best = f1; bestPhi = x1; }
        if (f2 < best) { best = f2; bestPhi = x2; }
        if (f1 < f2) {
          c = x2; x2 = x1; f2 = f1; x1 = c - g * (c - a);
          f1 = first_angle(src, rs, u, e1, e2, x1, step, maxAngle, b, interacting, exclude);
        } else {
          a = x1; x1 = x2; f1 = f2; x2 = a + g * (c - a);
          f2 = first_angle(src, rs, u, e1, e2, x2, step, maxAngle, b, interacting, exclude);
        }
      }
      if (f1 < best) { best = f1; bestPhi = x1; }
      if (f2 < best) { best = f2; bestPhi = x2; }
      pole = ray(u, e1, e2, bestPhi, best);
      return true;
    }

    bool ContactDB::hbond_cutoff_angle(atom const& src, double rs, Point const& u, Point const& e1,
                                       Point const& e2, double maxAngle, atom const& b,
                                       af::shared<atom> const& interacting,
                                       af::shared<atom> const& exclude, double& theta)
    {
      // Angle from u at which b's dots turn from a too-close H-bond, scored as a clash, into an
      // H-bond, to 1e-12 radians; false if b's dot at u is no clash or ray 0 never turns.
      DotScorer::CheckDotResult res;
      if (!caused_by(src, u * rs, b, interacting, exclude, res) || res.overlapType != DotScorer::Clash) {
        return false;
      }
      double step = 0.25 / std::sqrt(m_dotCache.density()) / rs, lo = 0;
      for (double t = step; t <= maxAngle; t += step) {
        if (!caused_by(src, ray(u, e1, e2, 0, t) * rs, b, interacting, exclude, res)) { return false; }
        if (res.overlapType == DotScorer::HydrogenBond) {
          double hi = t;
          while (hi - lo > 1e-12) {
            double mid = 0.5 * (lo + hi);
            if (caused_by(src, ray(u, e1, e2, 0, mid) * rs, b, interacting, exclude, res)
                && res.overlapType == DotScorer::HydrogenBond) { hi = mid; }
            else { lo = mid; }
          }
          theta = hi;
          return true;
        }
        if (res.overlapType != DotScorer::Clash) { return false; }
        lo = t;
      }
      return false;
    }

    af::shared<DotScorer::CheckDotResult> ContactDB::oriented_dots(atom const& src, double srcVdw,
      af::shared<atom> const& interacting, af::shared<atom> const& exclude)
    {
      af::shared<DotScorer::CheckDotResult> ret;
      if (srcVdw <= 0) { return ret; }
      std::map<double, af::shared<Point> >::iterator it = m_polar.find(srcVdw);
      if (it == m_polar.end()) {
        it = m_polar.insert(std::make_pair(srcVdw, polar_dots(srcVdw, m_dotCache.density()))).first;
      }
      af::shared<Point> const& polar = it->second;
      Point const& s = src.data->xyz;
      double rs = srcVdw, rp = m_probeRadius, rsp = rs + rp;
      DotScorer::CheckDotResult res;

      for (size_t i = 0; i < interacting.size(); i++) {
        atom const& b = interacting[i];
        Point const& bXYZ = b.data->xyz;
        double rb = m_info.getMappingFor(b).getVdwRadius(), rbp = rb + rp;
        Point toB = bXYZ - s;
        double d = toB.length();
        if (d == 0) { continue; }
        Point u = toB / d;
        // check_dot() lets b cause only dots whose probe centre, rsp out from s, is within
        // rbp of b: a cap of half-angle acos(cosReach) about u.
        double cosReach = (rsp*rsp + d*d - rbp*rbp) / (2 * rsp * d);
        if (cosReach > 1) { continue; }
        double capAngle = std::acos(std::max(-1.0, cosReach));
        Point pole = deepest_direction(s, rs, bXYZ, exclude);
        // Another atom can claim the deepest untrimmed point, as a water's Phantom Hydrogen
        // does toward an acceptor; then search for the deepest point b does cause.
        if (!caused_by(src, pole * rs, b, interacting, exclude, res)) {
          Point found;
          if (search_pole(src, rs, u, b, capAngle, interacting, exclude, found)) { pole = found; }
        }
        double reach = capAngle + std::acos(std::max(-1.0, std::min(1.0, pole * u)));
        double minZ = (reach >= scitbx::constants::pi) ? -2 * rs : rs * std::cos(reach) - 1e-9;
        Point e1 = roll_axis(s, pole, b, interacting, exclude);
        Point e2 = pole.cross(e1);
        // An H-bond too close at u has its deepest H-bond dots on a circle about u; warp each
        // dot's angle from the pole, piecewise linearly, to put the dot nearest that circle on it,
        // and turn the layout to put that dot on ray 0, where the circle was found.
        double pi = scitbx::constants::pi, from = -1, to = -1, theta;
        if (polar.size() > 1 && pole * u > 1 - 1e-12
            && hbond_cutoff_angle(src, rs, pole, e1, e2, capAngle, b, interacting, exclude, theta)) {
          size_t nearest = 1;
          for (size_t k = 1; k < polar.size(); k++) {
            double t = std::acos(std::max(-1.0, std::min(1.0, polar[k][2] / rs)));
            if (from < 0 || std::fabs(t - theta) < std::fabs(from - theta)) { from = t; nearest = k; }
          }
          to = theta;
          double psi = std::atan2(polar[nearest][1], polar[nearest][0]);
          Point f1 = e1 * std::cos(psi) - e2 * std::sin(psi);
          e2 = e1 * std::sin(psi) + e2 * std::cos(psi);
          e1 = f1;
        }

        for (size_t k = 0; k < polar.size(); k++) {
          Point q = polar[k];
          if (k > 0 && from > 0 && from < pi) {
            double t = std::acos(std::max(-1.0, std::min(1.0, q[2] / rs)));
            double w = (t <= from) ? t * to / from : to + (t - from) * (pi - to) / (pi - from);
            double xy = std::sqrt(q[0]*q[0] + q[1]*q[1]);
            double scale = (xy > 1e-12) ? rs * std::sin(w) / xy : 0;
            q = Point(q[0] * scale, q[1] * scale, rs * std::cos(w));
          }
          if (q[2] < minZ) { break; }
          Point off = e1 * q[0] + e2 * q[1] + pole * q[2];
          if ((s + off * (rsp / rs) - bXYZ).length_sq() > rbp * rbp) { continue; }
          // Each pair keeps only the dots it causes; the other pairs' spheres cover the rest.
          if (!caused_by(src, off, b, interacting, exclude, res)) { continue; }
          res.dotOffset = off;
          ret.push_back(res);
        }
      }
      return ret;
    }

  }
}
