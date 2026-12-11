#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <string>
#include <vector>
#include <boost/cstdint.hpp>
#include <mmtbx/alignment/tables.h>
#include <scitbx/array_family/accessors/c_grid.h>

namespace mmtbx {
//! Sequence alignment tools.
namespace alignment {

    namespace detail {

    template<typename T>
    inline T maximum( T a, T b ) { return a < b ? b : a ; }

    template<typename T>
    inline T maximum( T a, T b, T c ) { return maximum( maximum(a,b), c ) ; }

}

namespace af=scitbx::af;


inline
int identity_f(char a, char b) {
  return int(a == b);
}

inline
int identity_f(std::string a, std::string b) {
  return int(a == b);
}

// position of each character in alphabet, -1 for a character not in it
inline
std::vector<int> alphabet_index(const char* alphabet) {
  std::vector<int> index(256, -1);
  for (int i=0; alphabet[i] != '\0'; i++) {
    index[static_cast<unsigned char>(alphabet[i])] = i;
  }
  return index;
}

inline
int dayhoff_f(char a, char b) {
  static const std::vector<int> AAs = alphabet_index("ACDEFGHIKLMNPQRSTVWY");
  int i = AAs[static_cast<unsigned char>(a)];
  int j = AAs[static_cast<unsigned char>(b)];
  if (i<0 || j<0) return 0;
  return dayhoff_mdm78_similarity_scores(i,j);
}

inline
int blosum50_f(char a, char b) {
  static const std::vector<int> AAs =
    alphabet_index("ABCDEFGHIKLMNPQRSTVWXYZ");
  int i = AAs[static_cast<unsigned char>(a)];
  int j = AAs[static_cast<unsigned char>(b)];
  if (i<0 || j<0) return 0;
  return blosum50_similarity_scores(i,j);
}

inline
int dayhoff_f(std::string a, std::string b) {
  return 0;
}

inline
int blosum50_f(std::string a, std::string b) {
  return 0;
}

inline
bool whole_number(float x) {
  return x == std::floor(x) && std::fabs(x) < 1048576;
}

enum similarity_code { identity_code, dayhoff_code, blosum50_code, no_code };

inline
similarity_code similarity_code_of(std::string const& descr) {
  if (descr == "identity") return identity_code;
  if (descr == "dayhoff") return dayhoff_code;
  if (descr == "blosum50") return blosum50_code;
  return no_code;
}

template<typename T>
int sim_fun_select(T a, T b, similarity_code code) {
  if (code == identity_code) return identity_f(a,b);
  if (code == dayhoff_code) return dayhoff_f(a,b);
  if (code == blosum50_code) return blosum50_f(a,b);
  return 0;
}

inline
int largest_similarity(similarity_code code) {
  int result = 0;
  for (int a=0; a<128; a++)
    for (int b=0; b<128; b++)
      result = std::max(result, std::abs(sim_fun_select(char(a), char(b), code)));
  return result;
}

class align {

private:
  float gop;
  float gep;

  inline
  float gap_cost(float width) {return gop + width*gep;}

  // each cell needs only the row above and the cell to its left, so D and I
  // are kept a row at a time
  template <typename T, typename DataType>
  void fill(
      DataType const& seq_a,
      DataType const& seq_b,
      af::shared<float> const& G,
      bool global,
      bool local,
      similarity_code code)
  {
    int m = seq_a.size();
    int n = seq_b.size();
    T g1 = T(gap_cost(1));
    T ge = T(gep);
    std::vector<T> M_up(n+1, 0);
    std::vector<T> M_row(n+1, 0);
    std::vector<T> D_up(n+1, 0);
    if (global) {
      for (int j=0; j<n+1; j++) M_up[j] = T(-gap_cost(j));
      for (int j=0; j<n+1; j++) M(0,j) = M_up[j];
    }
    T best = 0;
    best_i = 0;
    best_j = 0;

    for (int i=1; i<=m; i++) {
      T Gi = T(G[i]);
      M_row[0] = global ? T(-gap_cost(i)) : T(0);
      M(i,0) = M_row[0];
      T I_left = 0;
      for (int j=1; j<=n; j++) {

        T d = (i==1) ? M_up[j]-g1 : std::max(M_up[j]-Gi, D_up[j]-ge);
        T in = (j==1) ? M_row[j-1]-g1 : std::max(M_row[j-1]-Gi, I_left-ge);
        T mm = detail::maximum( M_up[j-1]+T(sim_fun_select(seq_a[i-1],seq_b[j-1],code)), d, in);
        if (local) {
          mm = std::max(mm, T(0));
          if (mm > best) {
            best = mm;
            best_i = i;
            best_j = j;
          }
        }
        D_up[j] = d;
        I_left = in;
        M_row[j] = mm;
        M(i,j) = mm;

        if (mm==d) E(i,j) = 1;        // deletion, i.e. of A[i]
        else if (mm==in) E(i,j) = -1; // insertion, i.e. of B[j]
        else E(i,j) = 0;
      }
      M_up.swap(M_row);
    }
  }

public:

  af::versa<float, af::c_grid<2> > M;
  af::versa<boost::int8_t, af::c_grid<2> > E;
  // first cell of highest M in row order, the end of a local alignment
  int best_i;
  int best_j;

  template <typename DataType>
  // we going to need std::string for sequence alignment
  // and array of strings for atom names alignment af::const_ref<std::string> const&
  align(
      DataType const& seq_a,
      DataType const& seq_b,
      af::const_ref<float> const& masking,
      std::string const& style = "global",
      float gap_opening_penalty=1,
      float gap_extension_penalty=1,
      std::string const& similarity_function="identity")
  {
    using namespace std;
    gop = gap_opening_penalty;
    gep = gap_extension_penalty;
    int m = seq_a.size();
    int n = seq_b.size();
    bool global = (style == "global");
    bool local = (style == "local");
    similarity_code code = similarity_code_of(similarity_function);

    M.resize(af::c_grid<2>(m+1, n+1), 0);
    E.resize(af::c_grid<2>(m+1, n+1), 0);
    af::shared<float> G;
    G.resize(m+1); // scale on gap penalty at position i for sequence a.
                   // If all 1 it is standard gap penalty

    for (int i=0; i<m+1; i++){
      if (i==0 || i==m) {
        G[i]=gap_cost(1);
      } else {
       float scale = masking[i];
       G[i] = scale*gap_cost(1); // cost of gap at i i_scale bigger than default
      }
    }

    // with whole number costs every value is a whole number, exact in float
    // while it is below 2^24, so integer arithmetic gives the same tables faster
    bool whole = whole_number(gop) && whole_number(gep);
    float largest_cost = std::max(std::fabs(gop), std::fabs(gep));
    for (int i=0; i<m+1; i++) {
      whole = whole && whole_number(G[i]);
      largest_cost = std::max(largest_cost, std::fabs(G[i]));
    }
    float largest_value = float(m+n+2)*(largest_cost + largest_similarity(code));
    if (whole && largest_value < 16777216) fill<int>(seq_a, seq_b, G, global, local, code);
    else fill<float>(seq_a, seq_b, G, global, local, code);
  }

}; // class align

}} // namespace mmtbx::alignment
