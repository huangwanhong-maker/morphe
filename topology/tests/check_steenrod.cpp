#include <morphe/check.hpp>
#include <morphe/topology/constructions.hpp>
#include <morphe/topology/steenrod.hpp>

#include <algorithm>
#include <cstddef>
#include <random>
#include <stdexcept>

using namespace morphe::topology;
using morphe::Suite;
namespace {
using Grades = std::vector<std::size_t>;

Filtration constant(const SimplicialComplex& k) {
  return lower_star_filtration(k,Grades(k.vertices));
}

void identities(Suite& s) {
  const auto k = simplex(6);
  std::mt19937 random(91);
  const auto random_cochain = [&](std::size_t p) {
    auto z = zero_cochain(k,p);
    for (auto& value : z) value = static_cast<int>(random()%7) - 3;
    return z;
  };
  bool homotopy = true;
  for (std::size_t a = 0; a <= 3; ++a)
    for (std::size_t b = 0; b <= 3; ++b)
      for (std::size_t i = 1; i <= std::min(a,b)+1 && i <= a+b; ++i) {
        const auto x = random_cochain(a), y = random_cochain(b);
        auto dx = coboundary(k,a,x), dy = coboundary(k,b,y);
        auto z = coboundary(k,a+b-i,cup_i_mod2(k,a,x,b,y,i));
        z = cochain_add(z,cup_i_mod2(k,a+1,dx,b,y,i));
        z = cochain_add(z,cup_i_mod2(k,a,x,b+1,dy,i));
        z = cochain_add(z,cup_i_mod2(k,a,x,b,y,i-1));
        z = cochain_add(z,cup_i_mod2(k,b,y,a,x,i-1));
        homotopy &= cochain_is_zero(cochain_mod(z,2));
      }
  s.require("cup-i cochain homotopy identity in mixed degrees",homotopy);
  auto nonclosed = zero_cochain(k,1);
  nonclosed[0] = 1;
  bool rejected = false;
  try {steenrod_square(k,1,nonclosed,1);} catch (const std::invalid_argument&) {rejected=true;}
  s.require("reject a non-cocycle",rejected);
}

void bockstein(Suite& s) {
  for (const auto& k : {projective_plane_6(),suspension(projective_plane_6()),
                        suspension(suspension(projective_plane_6()))}) {
    const auto n = k.dimension()-1;
    const auto z = cohomology_mod_p(k,n,2).cocycle_representatives.at(0);
    const auto target = cohomology_mod_p(k,n+1,2);
    s.require("Sq^0 is the identity",steenrod_square(k,n,z,0) == z);
    auto beta = coboundary(k,n,z);
    for (auto& value : beta) value = value / morphe::arithmetic::Integer(2);
    const auto sq = steenrod_square(k,n,z,1);
    s.require("Sq^1 survives suspension",!is_coboundary_mod_p(target,sq));
    s.require("Sq^1 equals the integral-lift mod-2 Bockstein",
              is_coboundary_mod_p(target,cochain_mod(cochain_sub(sq,beta),2)));
    auto potential = zero_cochain(k,n-1);
    potential[0] = 1;
    const auto changed = cochain_add(z,coboundary(k,n-1,potential));
    const auto other = steenrod_square(k,n,changed,1);
    s.require("changing the representative gives the same class",
              is_coboundary_mod_p(target,cochain_mod(cochain_sub(sq,other),2)));
  }
}

SimplicialComplex wedge(std::size_t a, std::size_t b) {
  auto first = simplex_boundary(a+1).facets();
  for (auto simplex : simplex_boundary(b+1).facets()) {
    for (auto& v : simplex) if (v) v += a+1;
    first.push_back(simplex);
  }
  return SimplicialComplex::from_facets(first);
}

void distinguish(Suite& s) {
  const auto cp = complex_projective_plane_9();
  s.equal("Kuehnel projective plane face counts",cp.counts(),Grades{9,36,84,90,36});
  const auto h = morphe::algebra::homology(filtered_morse(cp,constant(cp)).reduced);
  s.require("integral CP2 homology",h[0].rank == 1 && h[1].str()=="0" && h[2].str()=="ℤ" &&
            h[3].str()=="0" && h[4].str()=="ℤ");
  s.equal("nonzero square H^2(CP2) to H^4(CP2)",steenrod_persistence(cp,constant(cp),2,2).rank_at(0,0),1u);
  const auto a = suspension(cp), b = wedge(3,5);
  const auto pa = morse_persistence(filtered_morse(a,constant(a))).diagram();
  const auto pb = morse_persistence(filtered_morse(b,constant(b))).diagram();
  bool same = true;
  for (std::size_t i = 0; i <= 5; ++i)
    same &= pa.betti(i,0) == pb.betti(i,0) && pa.betti(i,0) == (i==0 || i==3 || i==5);
  s.require("suspended CP2 and S3 wedge S5 have the same ordinary cohomology ring",same);
  s.equal("Sq^2 in degree 3 on suspended CP2",steenrod_persistence(a,constant(a),3,2).rank_at(0,0),1u);
  s.equal("Sq^2 in degree 3 on S3 wedge S5",steenrod_persistence(b,constant(b),3,2).rank_at(0,0),0u);
  auto torus = torus_7();
  s.require("all degree-one squares vanish on the torus",steenrod_persistence(torus,constant(torus),1,1).intervals.empty());
  s.require("instability",steenrod_persistence(torus,constant(torus),0,1).intervals.empty());
  auto subdivision = barycentric_subdivision(projective_plane_6());
  s.equal("Sq^1 under subdivision",steenrod_persistence(subdivision,constant(subdivision),1,1).rank_at(0,0),1u);
}

void persistent(Suite& s) {
  // Three disjoint copies of RP2, each later coned off. At grade 5 one
  // class disappears as another arrives. Betti numbers miss this exchange.
  const Grades birth{2,3,5}, death{5,7,8};
  std::vector<Simplex> facets;
  Grades grades;
  for (std::size_t i = 0; i < 3; ++i) {
    for (auto simplex : cone(projective_plane_6()).facets()) {
      for (auto& v : simplex) v += 7*i;
      facets.push_back(simplex);
    }
    grades.insert(grades.end(),6,birth[i]);
    grades.push_back(death[i]);
  }
  const auto k = SimplicialComplex::from_facets(facets);
  const auto f = lower_star_filtration(k,grades);
  const auto image = steenrod_persistence(k,f,1,1);
  const std::vector<ImageInterval> expected{{2,5,1},{3,7,1},{5,8,1}};
  s.require("image barcode recovers simultaneous birth and death",image.intervals==expected);
  s.require("equal dimensions, non-isomorphism",image.rank_at(4,4)==2 && image.rank_at(5,5)==2 && image.rank_at(4,5)==1);
  bool ranks = true;
  for (std::size_t i = 0; i < image.stages.size(); ++i)
    for (std::size_t j = i; j < image.stages.size(); ++j)
      ranks &= image.ranks[i][j] == image.rank_at(image.stages[i],image.stages[j]);
  s.require("rank inversion recovers all image ranks",ranks);

  auto rp = projective_plane_6();
  const Filtration skeleton{Grades(6,0),Grades(15,1),Grades(10,4),{}};
  const auto delayed = steenrod_persistence(rp,skeleton,1,1);
  s.require("image born with the target class",delayed.intervals==std::vector<ImageInterval>{{4,std::nullopt,1}});
  const auto identity = steenrod_persistence(rp,skeleton,1,0);
  s.require("Sq^0 includes all simultaneous bars with multiplicity",
            identity.intervals==std::vector<ImageInterval>{{1,4,9},{1,std::nullopt,1}});

  std::mt19937 rng(303);
  bool equal = true;
  for (int trial = 0; trial < 12; ++trial) {
    auto g = grades;
    for (auto& u : g) u = rng()%6;
    const auto filtration = lower_star_filtration(k,g);
    const auto d = persistent_homology(k.cw(),filtration);
    const auto sq = steenrod_persistence(k,filtration,1,0);
    for (std::size_t i = 0; i < 6; ++i)
      for (std::size_t j = i; j < 6; ++j) {
        std::size_t count = 0;
        for (const auto& bar : d.intervals)
          if (bar.dimension == 1 && bar.birth <= i && (!bar.death || j < *bar.death)) ++count;
        equal &= sq.rank_at(i,j)==count;
      }
  }
  s.require("Sq^0 vs independent full boundary reduction on 12 filtrations",equal);
}
}  // namespace

int main() {
  Suite s;
  identities(s);
  bockstein(s);
  distinguish(s);
  persistent(s);
  return s.done();
}
