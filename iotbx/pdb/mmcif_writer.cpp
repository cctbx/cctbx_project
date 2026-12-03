#include <iotbx/pdb/mmcif_writer.h>
#include <iotbx/pdb/common_residue_names.h>
#include <iotbx/pdb/hybrid_36_cpp.h>
#include <clocale>
#include <cstdio>
#include <cstring>
#include <limits>
#include <set>
#include <sstream>
#include <stdexcept>
#include <vector>

namespace iotbx { namespace pdb { namespace mmcif {

  namespace {

    // The ASCII characters of Python's str.isspace().
    bool
    is_ascii_space(char c)
    {
      return c == ' ' || (c >= '\t' && c <= '\r')
        || (c >= '\x1c' && c <= '\x1f');
    }

    // The other characters of Python's str.isspace(), as UTF-8: U+0085,
    // U+00A0 (two bytes); U+1680, U+2000..U+200A, U+2028, U+2029, U+202F,
    // U+205F, U+3000 (three bytes).
    bool
    is_utf8_space(unsigned char a, unsigned char b)
    {
      return a == 0xc2 && (b == 0x85 || b == 0xa0);
    }

    bool
    is_utf8_space(unsigned char a, unsigned char b, unsigned char c)
    {
      if (a == 0xe1) return b == 0x9a && c == 0x80;
      if (a == 0xe2 && b == 0x80) {
        return (c >= 0x80 && c <= 0x8a) || c == 0xa8 || c == 0xa9
          || c == 0xaf;
      }
      if (a == 0xe2) return b == 0x81 && c == 0x9f;
      return a == 0xe3 && b == 0x80 && c == 0x80;
    }

    // The number of bytes of the str.isspace() character at the start of
    // [begin, end), or 0.
    std::size_t
    space_at_start(const char* begin, const char* end)
    {
      const unsigned char* s = reinterpret_cast<const unsigned char*>(begin);
      std::size_t n = end - begin;
      if (n >= 1 && is_ascii_space(begin[0])) return 1;
      if (n >= 2 && is_utf8_space(s[0], s[1])) return 2;
      if (n >= 3 && is_utf8_space(s[0], s[1], s[2])) return 3;
      return 0;
    }

    // The same for the character that ends at end.
    std::size_t
    space_at_end(const char* begin, const char* end)
    {
      const unsigned char* s = reinterpret_cast<const unsigned char*>(end);
      std::size_t n = end - begin;
      if (n >= 1 && is_ascii_space(end[-1])) return 1;
      if (n >= 2 && is_utf8_space(s[-2], s[-1])) return 2;
      if (n >= 3 && is_utf8_space(s[-3], s[-2], s[-1])) return 3;
      return 0;
    }

    // Python's str.strip() of the UTF-8 text [begin, end).
    std::string
    python_strip(const char* begin, const char* end)
    {
      while (true) {
        std::size_t n = space_at_start(begin, end);
        if (n == 0) break;
        begin += n;
      }
      while (true) {
        std::size_t n = space_at_end(begin, end);
        if (n == 0) break;
        end -= n;
      }
      return std::string(begin, end);
    }

    std::string
    python_strip(std::string const& s)
    {
      return python_strip(s.data(), s.data() + s.size());
    }

    std::string
    python_strip(const char* s)
    {
      return python_strip(s, s + std::strlen(s));
    }

    // Python's "%.<precision>f" % value. snprintf rounds as Python does,
    // but spells a NaN with its sign on some platforms (-nan, -nan(ind))
    // and writes the decimal point of LC_NUMERIC, a comma in many locales
    // once something calls setlocale(LC_ALL, "") (wxtbx.plots does).
    // radix is that decimal point.
    std::string
    format_fixed(double value, int precision, std::string const& radix)
    {
      if (precision < 0) {
        std::ostringstream o;
        o << "negative precision: " << precision;
        throw std::invalid_argument(o.str());
      }
      char buffer[64];
      int n = std::snprintf(buffer, sizeof(buffer), "%.*f", precision, value);
      if (n < 0) throw std::runtime_error("snprintf failed");
      std::string result;
      if (static_cast<std::size_t>(n) < sizeof(buffer)) {
        result.assign(buffer, n);
      }
      else {
        std::vector<char> big(n + 1);
        std::snprintf(&big[0], big.size(), "%.*f", precision, value);
        result.assign(&big[0], n);
      }
      // A value that is not finite has no digit first: the C library
      // writes nan, -nan, -nan(ind) or nan(snan), inf or -inf; Python
      // writes nan, inf or -inf. The text is tested, not std::isnan, which
      // -ffast-math folds to false.
      std::size_t first = result[0] == '-' ? 1 : 0;
      if (result[first] < '0' || result[first] > '9') {
        if (result[first] == 'n' || result[first] == 'N') return "nan";
        return first ? "-inf" : "inf";
      }
      if (radix != ".") {
        std::size_t i = result.find(radix);
        if (i != std::string::npos) result.replace(i, radix.size(), ".");
      }
      return result;
    }

    std::string
    decimal(long value)
    {
      char buffer[32];
      int n = std::snprintf(buffer, sizeof(buffer), "%ld", value);
      return std::string(buffer, n);
    }

    // _atom_site.pdbx_formal_charge as the Python reference writes it:
    // charge_tidy, then the sign in front ("2-" is -2, "2+" is 2), ? for
    // none.
    std::string
    formal_charge(hierarchy::atom const& atom)
    {
      boost::optional<std::string> tidy = atom.charge_tidy();
      if (!tidy) return "?";
      std::string charge = python_strip(*tidy);
      if (charge.empty()) return "?";
      if (charge.size() == 2) {
        if (charge[1] == '-') return std::string("-") + charge[0];
        return charge.substr(0, 1);
      }
      return charge;
    }

    void
    check_size(
      const char* name,
      std::size_t size,
      const char* level,
      std::size_t expected)
    {
      if (size != expected) {
        std::ostringstream o;
        o << "atom_site_labels." << name << " has " << size
          << " values, expected one per " << level << ": " << expected;
        throw std::invalid_argument(o.str());
      }
    }

    // Python's len() of the UTF-8 text s: the bytes that do not continue a
    // character (10xxxxxx).
    std::size_t
    python_len(std::string const& s)
    {
      std::size_t n = 0;
      for (std::size_t i = 0; i < s.size(); i++) {
        if ((static_cast<unsigned char>(s[i]) & 0xc0) != 0x80) n++;
      }
      return n;
    }

    // The first atom called name in the atom groups of rg.
    boost::optional<hierarchy::atom>
    get_atom(hierarchy::residue_group const& rg, const char* name)
    {
      std::vector<hierarchy::atom_group> const& ags = rg.atom_groups();
      for (std::size_t i = 0; i < ags.size(); i++) {
        boost::optional<hierarchy::atom> atom = ags[i].get_atom(name);
        if (atom) return atom;
      }
      return boost::optional<hierarchy::atom>();
    }

    // rg_prev and rg_next are joined by a peptide (C-N) or a
    // phosphodiester (O3'-P) bond: a distance under 2 Angstrom.
    bool
    backbone_linked(
      hierarchy::residue_group const& rg_prev,
      hierarchy::residue_group const& rg_next)
    {
      static const char* const names[2][2] = {{"C", "N"}, {"O3'", "P"}};
      for (std::size_t i = 0; i < 2; i++) {
        boost::optional<hierarchy::atom>
          a_prev = get_atom(rg_prev, names[i][0]);
        if (!a_prev) continue;
        boost::optional<hierarchy::atom>
          a_next = get_atom(rg_next, names[i][1]);
        if (a_next && a_prev->distance(*a_next) < 2.0) return true;
      }
      return false;
    }

    // "poly", "water" or "ligand" for each residue group of a chain. A
    // residue name outside the polymer and water classes (a ligand code
    // given to a modified amino acid, UNK, a cap) is a polymer residue when
    // backbone-linked to a neighbour in the chain.
    std::vector<std::string>
    residue_group_kinds(std::vector<hierarchy::residue_group> const& rgs)
    {
      std::vector<std::string> result;
      result.reserve(rgs.size());
      for (std::size_t i = 0; i < rgs.size(); i++) {
        std::vector<hierarchy::atom_group> const& ags = rgs[i].atom_groups();
        if (ags.empty()) {
          // no hierarchy text in the message: bytes that are not valid
          // UTF-8 would turn the IndexError into a UnicodeDecodeError
          throw std::out_of_range("residue group without atom groups");
        }
        std::string resname = python_strip(ags[0].data->resname);
        std::string const& residue_class = common_residue_names::get_class(
          resname);
        if (   residue_class == "common_amino_acid"
            || residue_class == "modified_amino_acid"
            || residue_class == "d_amino_acid"
            || residue_class == "common_rna_dna"
            || residue_class == "modified_rna_dna") {
          result.push_back("poly");
        }
        else if (residue_class == "common_water") {
          result.push_back("water");
        }
        else if ((i > 0 && backbone_linked(rgs[i-1], rgs[i]))
              || (i+1 < rgs.size() && backbone_linked(rgs[i], rgs[i+1]))) {
          result.push_back("poly");
        }
        else {
          result.push_back("ligand");
        }
      }
      return result;
    }

    // The first atom of the chain in hierarchy order.
    hierarchy::atom const&
    first_atom(hierarchy::chain const& chain)
    {
      std::vector<hierarchy::residue_group> const&
        rgs = chain.residue_groups();
      for (std::size_t i_rg = 0; i_rg < rgs.size(); i_rg++) {
        std::vector<hierarchy::atom_group> const&
          ags = rgs[i_rg].atom_groups();
        for (std::size_t i_ag = 0; i_ag < ags.size(); i_ag++) {
          if (!ags[i_ag].atoms().empty()) return ags[i_ag].atoms()[0];
        }
      }
      // no hierarchy text in the message, as in residue_group_kinds
      throw std::out_of_range("chain without atoms");
    }

  } // namespace <anonymous>

  std::string
  label_asym_id_from_index(std::size_t index, unsigned maximum_length)
  {
    std::size_t j = index;
    // n is the number of ids of the current length; once that passes the
    // largest std::size_t, n stays there, still above j
    std::size_t n = 26;
    for (unsigned length = 1; length <= maximum_length; length++) {
      if (j < n) {
        std::string result(length, 'A');
        for (std::size_t i = length; i > 0; i--) {
          result[i-1] = static_cast<char>('A' + j % 26);
          j /= 26;
        }
        return result;
      }
      j -= n;
      if (n > std::numeric_limits<std::size_t>::max() / 26) {
        n = std::numeric_limits<std::size_t>::max();
      }
      else {
        n *= 26;
      }
    }
    std::ostringstream o;
    o << "label_asym_id index out of range: " << index;
    throw std::out_of_range(o.str());
  }

  std::string
  auth_seq_id_from_residue_group(
    hierarchy::residue_group const& residue_group)
  {
    std::string resseq = python_strip(residue_group.data->resseq.elems);
    if (python_len(resseq) == 4) {
      return decimal(hybrid_36::decode(4U, resseq));
    }
    return resseq;
  }

  std::string
  auth_asym_id_from_chain(
    hierarchy::chain const& chain, bool segid_as_auth_segid)
  {
    std::string const& chain_id = chain.data->id;
    std::string result = chain_id;
    if (!segid_as_auth_segid) {
      std::string segid = python_strip(first_atom(chain).data->segid.elems);
      if (python_len(segid) > python_len(chain_id)) result = segid;
    }
    if (python_strip(result).empty()) return "";
    return result;
  }

  hierarchy_label_ids
  label_ids_from_hierarchy(hierarchy::root const& root)
  {
    hierarchy_label_ids result;
    std::vector<hierarchy::model> const& models = root.models();
    std::size_t number_label_asym_id = 0;
    // label_seq_id steps when this key changes; it is not reset, across
    // chains and models
    std::string prev_ac_key;
    for (std::size_t i_model = 0; i_model < models.size(); i_model++) {
      std::vector<hierarchy::chain> const& chains = models[i_model].chains();
      for (std::size_t i_chain = 0; i_chain < chains.size(); i_chain++) {
        hierarchy::chain const& chain = chains[i_chain];
        std::vector<hierarchy::residue_group> const&
          rgs = chain.residue_groups();
        std::vector<std::string> kinds = residue_group_kinds(rgs);
        std::string previous; // empty before the chain's first residue group
        long label_seq_id = 0;
        for (std::size_t i_rg = 0; i_rg < rgs.size(); i_rg++) {
          hierarchy::residue_group const& rg = rgs[i_rg];
          std::string const& kind = kinds[i_rg];
          if (kind == "ligand") {
            // every ligand gets its own label_asym_id
            if (!previous.empty()) number_label_asym_id++;
          }
          else if (kind != previous && !previous.empty()) {
            // a polymer or water run starts
            number_label_asym_id++;
          }
          result.rg_label_asym_id.push_back(
            label_asym_id_from_index(number_label_asym_id));
          result.rg_memory_id.push_back(rg.memory_id());
          previous = kind;
          std::string cur_ac_key = chain.data->id + rg.data->resseq.elems
            + rg.data->icode.elems;
          if (cur_ac_key != prev_ac_key) {
            label_seq_id++;
            prev_ac_key = cur_ac_key;
          }
          std::string label_seq_id_str = kind == "poly"
            ? decimal(label_seq_id) : std::string(".");
          std::vector<hierarchy::atom_group> const& ags = rg.atom_groups();
          for (std::size_t i_ag = 0; i_ag < ags.size(); i_ag++) {
            result.ag_label_seq_id.push_back(label_seq_id_str);
            result.ag_memory_id.push_back(ags[i_ag].memory_id());
          }
        }
        number_label_asym_id++; // up for each chain
      }
      number_label_asym_id++; // up for each model
    }
    return result;
  }

  atom_site_labels
  atom_site_labels_from_hierarchy(
    hierarchy::root const& root,
    bool segid_as_auth_segid)
  {
    // The label ids first, then the auth ids in hierarchy order: the
    // exception type of the getters called in hierarchy order, whose first
    // label getter builds the label ids of the whole hierarchy.
    hierarchy_label_ids ids = label_ids_from_hierarchy(root);
    atom_site_labels result;
    result.rg_label_asym_id = ids.rg_label_asym_id;
    result.ag_label_seq_id = ids.ag_label_seq_id;
    std::vector<hierarchy::model> const& models = root.models();
    std::size_t i_rg_all = 0;
    for (std::size_t i_model = 0; i_model < models.size(); i_model++) {
      std::vector<hierarchy::chain> const& chains = models[i_model].chains();
      for (std::size_t i_chain = 0; i_chain < chains.size(); i_chain++) {
        hierarchy::chain const& chain = chains[i_chain];
        std::vector<hierarchy::residue_group> const&
          rgs = chain.residue_groups();
        std::string auth_asym_id = auth_asym_id_from_chain(
          chain, segid_as_auth_segid);
        if (auth_asym_id.empty()) {
          // a blank auth_asym_id would not be read back
          if (rgs.empty()) {
            throw std::out_of_range(
              "chain with a blank id has no residue groups");
          }
          auth_asym_id = ids.rg_label_asym_id[i_rg_all];
        }
        result.chain_auth_asym_id.push_back(auth_asym_id);
        for (std::size_t i_rg = 0; i_rg < rgs.size(); i_rg++) {
          result.rg_auth_seq_id.push_back(
            auth_seq_id_from_residue_group(rgs[i_rg]));
        }
        i_rg_all += rgs.size();
      }
    }
    return result;
  }

  atom_site_output
  atom_site_columns_from_hierarchy(
    hierarchy::root const& root,
    atom_site_labels const& labels,
    int coordinate_precision,
    int occupancy_precision,
    int b_iso_precision,
    int u_aniso_precision,
    int resolution_precision,
    bool segid_as_auth_segid,
    bool output_break_records)
  {
    std::vector<hierarchy::model> const& models = root.models();
    std::size_t n_chains = 0;
    std::size_t n_rgs = 0;
    std::size_t n_ags = 0;
    std::size_t n_atoms = 0;
    for (std::size_t i_model = 0; i_model < models.size(); i_model++) {
      std::vector<hierarchy::chain> const& chains = models[i_model].chains();
      n_chains += chains.size();
      for (std::size_t i_chain = 0; i_chain < chains.size(); i_chain++) {
        std::vector<hierarchy::residue_group> const&
          rgs = chains[i_chain].residue_groups();
        n_rgs += rgs.size();
        for (std::size_t i_rg = 0; i_rg < rgs.size(); i_rg++) {
          std::vector<hierarchy::atom_group> const&
            ags = rgs[i_rg].atom_groups();
          n_ags += ags.size();
          for (std::size_t i_ag = 0; i_ag < ags.size(); i_ag++) {
            n_atoms += ags[i_ag].atoms_size();
          }
        }
      }
    }
    check_size("chain_auth_asym_id", labels.chain_auth_asym_id.size(),
      "chain", n_chains);
    check_size("rg_label_asym_id", labels.rg_label_asym_id.size(),
      "residue group", n_rgs);
    check_size("rg_auth_seq_id", labels.rg_auth_seq_id.size(),
      "residue group", n_rgs);
    check_size("ag_label_seq_id", labels.ag_label_seq_id.size(),
      "atom group", n_ags);

    atom_site_output out;
    af::shared<std::string>* per_atom[] = {
      &out.group_pdb, &out.id, &out.label_atom_id, &out.auth_atom_id,
      &out.label_alt_id, &out.label_comp_id, &out.auth_asym_id,
      &out.auth_seq_id, &out.ins_code, &out.cartn_x, &out.cartn_y,
      &out.cartn_z, &out.occupancy, &out.b_iso, &out.type_symbol,
      &out.formal_charge, &out.fp, &out.fdp, &out.resolution,
      &out.label_asym_id, &out.label_entity_id, &out.label_seq_id,
      &out.model_num};
    for (std::size_t i = 0; i < sizeof(per_atom) / sizeof(per_atom[0]); i++) {
      per_atom[i]->reserve(n_atoms);
    }
    if (segid_as_auth_segid) out.auth_segid.reserve(n_atoms);
    if (output_break_records) out.auth_break.reserve(n_atoms);

    std::string const radix(std::localeconv()->decimal_point);
    static const std::string atom_record("ATOM");
    static const std::string hetatm_record("HETATM");
    static const std::string null_value(".");
    static const std::string unknown_value("?");
    // _atom_site.id is the key of the loop. The serial restarts in every
    // model, so in a multi-model hierarchy the id is the row number; the
    // anisotrop id is the same value.
    bool multi_model = models.size() > 1;
    long i_row = 0;
    std::size_t i_chain_all = 0;
    std::size_t i_rg_all = 0;
    std::size_t i_ag_all = 0;
    std::set<std::string> chem_comp_ids;
    std::set<std::string> struct_asym_ids;
    for (std::size_t i_model = 0; i_model < models.size(); i_model++) {
      hierarchy::model const& model = models[i_model];
      std::string model_num = model.data->id.empty()
        ? std::string("1") : python_strip(model.data->id);
      // Set once per model, not per chain: the first residue group of
      // every chain but a model's first gets auth_break 1 when it is not
      // linked to the previous one (the Python reference does this).
      bool is_first_in_chain = true;
      std::vector<hierarchy::chain> const& chains = model.chains();
      for (std::size_t i_chain = 0; i_chain < chains.size(); i_chain++) {
        std::string const&
          auth_asym_id = labels.chain_auth_asym_id[i_chain_all++];
        std::vector<hierarchy::residue_group> const&
          rgs = chains[i_chain].residue_groups();
        for (std::size_t i_rg = 0; i_rg < rgs.size(); i_rg++) {
          hierarchy::residue_group const& rg = rgs[i_rg];
          bool is_first_after_break = !(
            is_first_in_chain || rg.data->link_to_previous);
          std::string const& label_asym_id = labels.rg_label_asym_id[i_rg_all];
          std::string const& auth_seq_id = labels.rg_auth_seq_id[i_rg_all];
          i_rg_all++;
          std::string icode(rg.data->icode.elems);
          if (icode == " " || icode.empty()) icode = unknown_value;
          std::vector<hierarchy::atom_group> const& ags = rg.atom_groups();
          for (std::size_t i_ag = 0; i_ag < ags.size(); i_ag++) {
            hierarchy::atom_group const& ag = ags[i_ag];
            std::string comp_id = python_strip(ag.data->resname);
            std::string const& label_seq_id = labels.ag_label_seq_id[i_ag_all];
            i_ag_all++;
            std::string const& label_alt_id = ag.data->altloc.empty()
              ? null_value : ag.data->altloc;
            std::vector<hierarchy::atom> const& atoms = ag.atoms();
            if (!atoms.empty()) {
              chem_comp_ids.insert(comp_id);
              if (struct_asym_ids.insert(label_asym_id).second) {
                out.struct_asym_ids.push_back(label_asym_id);
              }
            }
            for (std::size_t i_atom = 0; i_atom < atoms.size(); i_atom++) {
              hierarchy::atom const& atom = atoms[i_atom];
              hierarchy::atom_data const& a = *atom.data;
              i_row++;
              std::string atom_id = decimal(
                multi_model ? i_row : static_cast<long>(atom.serial_as_int()));
              std::string name = python_strip(a.name.elems);
              out.group_pdb.push_back(a.hetero ? hetatm_record : atom_record);
              out.id.push_back(atom_id);
              out.label_atom_id.push_back(name);
              out.auth_atom_id.push_back(name);
              out.label_alt_id.push_back(label_alt_id);
              out.label_comp_id.push_back(comp_id);
              out.auth_asym_id.push_back(auth_asym_id);
              out.auth_seq_id.push_back(auth_seq_id);
              out.ins_code.push_back(icode);
              out.cartn_x.push_back(
                format_fixed(a.xyz[0], coordinate_precision, radix));
              out.cartn_y.push_back(
                format_fixed(a.xyz[1], coordinate_precision, radix));
              out.cartn_z.push_back(
                format_fixed(a.xyz[2], coordinate_precision, radix));
              out.occupancy.push_back(
                format_fixed(a.occ, occupancy_precision, radix));
              out.b_iso.push_back(format_fixed(a.b, b_iso_precision, radix));
              out.type_symbol.push_back(python_strip(a.element.elems));
              out.formal_charge.push_back(formal_charge(atom));
              if (a.fp == 0 && a.fdp == 0) {
                out.fp.push_back(null_value);
                out.fdp.push_back(null_value);
              }
              else {
                out.fp.push_back(format_fixed(a.fp, 4, radix));
                out.fdp.push_back(format_fixed(a.fdp, 4, radix));
              }
              out.resolution.push_back(
                format_fixed(a.resolution, resolution_precision, radix));
              out.label_asym_id.push_back(label_asym_id);
              out.label_entity_id.push_back(unknown_value);
              out.label_seq_id.push_back(label_seq_id);
              out.model_num.push_back(model_num);
              if (segid_as_auth_segid) {
                out.auth_segid.push_back(std::string(a.segid.elems));
              }
              if (output_break_records) {
                out.auth_break.push_back(is_first_after_break ? "1" : "0");
              }
              if (atom.uij_is_defined()) {
                out.aniso_id.push_back(atom_id);
                out.aniso_auth_atom_id.push_back(name);
                out.aniso_label_alt_id.push_back(label_alt_id);
                out.aniso_auth_comp_id.push_back(comp_id);
                out.aniso_auth_asym_id.push_back(auth_asym_id);
                out.aniso_auth_seq_id.push_back(auth_seq_id);
                out.aniso_ins_code.push_back(icode);
                out.aniso_u11.push_back(
                  format_fixed(a.uij[0], u_aniso_precision, radix));
                out.aniso_u22.push_back(
                  format_fixed(a.uij[1], u_aniso_precision, radix));
                out.aniso_u33.push_back(
                  format_fixed(a.uij[2], u_aniso_precision, radix));
                out.aniso_u12.push_back(
                  format_fixed(a.uij[3], u_aniso_precision, radix));
                out.aniso_u13.push_back(
                  format_fixed(a.uij[4], u_aniso_precision, radix));
                out.aniso_u23.push_back(
                  format_fixed(a.uij[5], u_aniso_precision, radix));
              }
              is_first_in_chain = false;
              is_first_after_break = false;
            }
          }
        }
      }
    }
    for (std::set<std::string>::const_iterator i = chem_comp_ids.begin();
         i != chem_comp_ids.end(); i++) {
      out.chem_comp_ids.push_back(*i);
    }
    return out;
  }

}}} // namespace iotbx::pdb::mmcif
