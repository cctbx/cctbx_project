#ifndef CCTBX_GEOMETRY_RESTRAINTS_NCS_COPY_LOOKUP_H
#define CCTBX_GEOMETRY_RESTRAINTS_NCS_COPY_LOOKUP_H

#include <cctbx/error.h>
#include <cctbx/import_scitbx_af.h>
#include <scitbx/array_family/shared.h>
#include <stdexcept>
#include <unordered_map>
#include <vector>

namespace cctbx { namespace geometry_restraints {

  /*! Thrown if the first atom of a restraint is in an NCS master and
      another of its atoms is not in that master.
   */
  struct not_in_ncs_master
  {
    not_in_ncs_master(
      std::size_t i_seq_,
      af::shared<std::size_t> const& master_iselection_)
    :
      i_seq(i_seq_),
      master_iselection(master_iselection_)
    {}

    std::size_t i_seq;
    af::shared<std::size_t> master_iselection;
  };

  namespace detail {

    //! array[i]; an IndexError in Python if there is none.
    template <typename ArrayType>
    typename ArrayType::value_type&
    checked_element(ArrayType& array, std::size_t i)
    {
      if (i >= array.size()) throw std::out_of_range("Index out of range.");
      return array[i];
    }

    template <typename ArrayType>
    typename ArrayType::value_type const&
    checked_element(ArrayType const& array, std::size_t i)
    {
      if (i >= array.size()) throw std::out_of_range("Index out of range.");
      return array[i];
    }

  } // namespace detail

  //! Atoms of NCS copies by the atoms of their NCS masters.
  /*! A group is the selection of a master and the selections of its
      copies: the atom at position k of a copy selection is the image of
      the atom at position k of the master selection. The positions in a
      master are those at the time of add_group(). The selections are
      shared with the caller, not copied.
   */
  class ncs_copy_lookup
  {
    public:
      struct group
      {
        af::shared<std::size_t> master_iselection;
        //! i_seq -> first position in master_iselection
        std::unordered_map<std::size_t, std::size_t> positions;
        std::vector<af::shared<std::size_t> > copy_iselections;
      };

      void
      add_group(af::shared<std::size_t> const& master_iselection)
      {
        groups_.push_back(group());
        group& g = groups_.back();
        g.master_iselection = master_iselection;
        for(std::size_t k=0;k<master_iselection.size();k++) {
          // insert() does not replace: the first position is kept
          g.positions.insert(std::make_pair(master_iselection[k], k));
        }
      }

      //! Adds a copy to the group that was added last.
      void
      add_copy(af::shared<std::size_t> const& copy_iselection)
      {
        CCTBX_ASSERT(groups_.size() != 0);
        groups_.back().copy_iselections.push_back(copy_iselection);
      }

      std::size_t
      n_groups() const { return groups_.size(); }

      //! Positions in a master of the atoms of one restraint.
      /*! The master is the first one that has i_seqs[0]. If there is
          none, the result is 0 and positions is empty. Otherwise all
          i_seqs have to be in that master (not_in_ncs_master is thrown
          if not), and positions[k] is the position of i_seqs[k] in it.
          ISeqsType: any array type with size() and operator[].
       */
      template <typename ISeqsType>
      group const*
      find(
        ISeqsType const& i_seqs,
        std::vector<std::size_t>& positions) const
      {
        typedef std::unordered_map<
          std::size_t, std::size_t>::const_iterator iter_t;
        positions.clear();
        if (groups_.size() == 0) return 0;
        CCTBX_ASSERT(i_seqs.size() != 0);
        for(std::size_t i_group=0;i_group<groups_.size();i_group++) {
          group const& g = groups_[i_group];
          iter_t p = g.positions.find(i_seqs[0]);
          if (p == g.positions.end()) continue;
          positions.push_back(p->second);
          for(std::size_t k=1;k<i_seqs.size();k++) {
            p = g.positions.find(i_seqs[k]);
            if (p == g.positions.end()) {
              throw not_in_ncs_master(i_seqs[k], g.master_iselection);
            }
            positions.push_back(p->second);
          }
          return &g;
        }
        return 0;
      }

    private:
      std::vector<group> groups_;
  };

}} // namespace cctbx::geometry_restraints

#endif // GUARD
