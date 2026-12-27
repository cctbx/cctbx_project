#ifndef CCTBX_SGTBX_SYMMETRY_EQUIVALENT_PAIR_INTERACTIONS_H
#define CCTBX_SGTBX_SYMMETRY_EQUIVALENT_PAIR_INTERACTIONS_H

#include <cctbx/sgtbx/site_symmetry_table.h>
#include <algorithm>
#include <vector>

namespace cctbx { namespace sgtbx {

  /*! \brief The images of site j, seen from site i, that the site
      symmetry of site i makes equivalent to the image given by rt_mx_ji
      (for a site with itself, also to that of the inverse of rt_mx_ji).
   */
  /*! Each image is kept once, under the key operation * special_op of
      site j, with the smallest operation that gives it. All keys come
      from multiply() or cancel() and are therefore cancelled: keys that
      are equal for rt_mx::operator==, which ignores the denominators,
      have the same numerators and denominators.
   */
  class symmetry_equivalent_pair_interactions
  {
    public:
      symmetry_equivalent_pair_interactions(
        site_symmetry_ops const& site_symmetry_ops_i,
        site_symmetry_ops const& site_symmetry_ops_j,
        bool i_seq_eq_j_seq,
        rt_mx const& rt_mx_ji)
      :
        special_op_j_(site_symmetry_ops_j.special_op())
      {
        af::const_ref<rt_mx> ssm_i = site_symmetry_ops_i.matrices().const_ref();
        af::const_ref<rt_mx> ssm_j = site_symmetry_ops_j.matrices().const_ref();
        if (!i_seq_eq_j_seq && ssm_i.size() == 1 && ssm_j.size() == 1) {
          rt_mx c = rt_mx_ji.cancel();
          keys_.push_back(c);
          values_.push_back(c);
          return;
        }
        for(std::size_t i=0;i<ssm_i.size();i++) {
          add(ssm_i[i], rt_mx_ji, ssm_j);
        }
        if (i_seq_eq_j_seq) {
          rt_mx rt_mx_ji_inv = rt_mx_ji.inverse();
          for(std::size_t i=0;i<ssm_i.size();i++) {
            add(ssm_i[i], rt_mx_ji_inv, ssm_j);
          }
        }
      }

      //! The smallest operation of each image, sorted.
      std::vector<rt_mx>
      get() const
      {
        std::vector<rt_mx> result(values_);
        std::stable_sort(result.begin(), result.end());
        return result;
      }

      //! True if rt_mx_ji gives one of the images.
      bool
      is_equivalent(rt_mx const& rt_mx_ji) const
      {
        return find(rt_mx_ji.multiply(special_op_j_));
      }

    protected:
      rt_mx special_op_j_;
      std::vector<rt_mx> keys_;
      std::vector<rt_mx> values_;

      bool
      find(rt_mx const& key) const
      {
        for(std::size_t i=0;i<keys_.size();i++) {
          if (keys_[i] == key) return true;
        }
        return false;
      }

      void
      add(
        rt_mx const& mi,
        rt_mx const& rt_mx_ji,
        af::const_ref<rt_mx> const& ssm_j)
      {
        rt_mx rt_mx_ji_eq = mi.multiply(rt_mx_ji);
        rt_mx rs = rt_mx_ji_eq.multiply(special_op_j_);
        if (find(rs)) return;
        rt_mx best = rt_mx_ji_eq;
        for(std::size_t j=0;j<ssm_j.size();j++) {
          rt_mx other = rt_mx_ji_eq.multiply(ssm_j[j]);
          if (other < best) best = other;
        }
        keys_.push_back(rs);
        values_.push_back(best);
      }
  };

  //! The equivalent pair interactions of two sites of a table.
  inline
  symmetry_equivalent_pair_interactions
  site_symmetry_table_pair_interactions(
    site_symmetry_table const& self,
    std::size_t i_seq,
    std::size_t j_seq,
    rt_mx const& rt_mx_ji)
  {
    return symmetry_equivalent_pair_interactions(
      self.get(i_seq), self.get(j_seq), i_seq == j_seq, rt_mx_ji);
  }

}} // namespace cctbx::sgtbx

#endif // GUARD
