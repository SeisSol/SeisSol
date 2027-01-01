// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "SymmetricTetrahedronRule.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <utility>
#include <utils/logger.h>
#include <vector>

namespace seissol::quadrature {

namespace {

/**
 * Orbits of a point under the permutations of the vertices, as patterns of barycentric
 * coordinates. With the parameters a, b, c:
 *   S1   AAAA  A = 1/4
 *   S4   AAAB  A = a, B = 1 - 3a
 *   S6   AABB  A = a, B = 1/2 - a                            (a < 1/4)
 *   S12  AABC  A = a, B = b, C = 1 - 2a - b                  (b < C)
 *   S24  ABCD  A = a, B = b, C = c, D = 1 - a - b - c        (a < b < c < D)
 */
enum class OrbitKind { S1, S4, S6, S12, S24 };

struct Orbit {
  OrbitKind kind;
  //! The weight of each point of the orbit, relative to the volume.
  double weight;
  std::array<double, 3> parameters;
};

struct Rule {
  std::size_t degree;
  std::vector<Orbit> orbits;
};

/**
 * The rules of quad_rules.SymmetricTet in SeisSol/matrices up to degree 14, as orbits sorted by
 * kind and then by parameters; values rounded to 20 significant digits. Sources (files in
 * src/quad_rules/tetrahedron there):
 *   degrees 1, 2, 3, 5, 6, 7, 8: F. D. Witherden, P. E. Vincent, On the identification of
 *     symmetric quadrature rules for finite element methods, Comput. Math. Appl. 69(10),
 *     1232-1241, 2015, via PyFR (BSD 3-Clause License, Copyright (c) 2012-2026 Imperial College
 *     London)
 *   degrees 9, 10: computed for SeisSol by a search over orbit structures
 *   degrees 11, 12, 14: Z. A. Worku, J. E. Hicken, D. W. Zingg, Very high-order symmetric
 *     positive-interior quadrature rules on triangles and tetrahedra, arXiv:2409.02027, 2024, via
 *     SummationByParts.jl (MIT License, Copyright (c) 2015 Jason Hicken)
 *   degree 13: F. D. Witherden, via PyFR (as above)
 */
const std::vector<Rule>& rules() {
  // one orbit per line; designators would spread every orbit over three lines
  // NOLINTBEGIN(modernize-use-designated-initializers)
  static const std::vector<Rule> Rules = {
      // witherden-vincent/witherden-vincent-n1-d1.txt
      {1,
       {
           {OrbitKind::S1, 1.0, {}},
       }},
      // witherden-vincent/witherden-vincent-n4-d2.txt
      {2,
       {
           {OrbitKind::S4, 0.25, {0.13819660112501051518}},
       }},
      // witherden-vincent/witherden-vincent-n8-d3.txt
      {3,
       {
           {OrbitKind::S4, 0.11378215746291264293, {0.10804724989842860412}},
           {OrbitKind::S4, 0.13621784253708735707, {0.32816330251638168679}},
       }},
      // witherden-vincent/witherden-vincent-n14-d5.txt
      {5,
       {
           {OrbitKind::S4, 0.073493043116361949544, {0.092735250310891226402}},
           {OrbitKind::S4, 0.1126879257180158508, {0.3108859192633006098}},
           {OrbitKind::S6, 0.042546020777081466438, {0.045503704125649649492}},
       }},
      // witherden-vincent/witherden-vincent-n24-d6.txt
      {6,
       {
           {OrbitKind::S4, 0.010077211055320642948, {0.040673958534611353116}},
           {OrbitKind::S4, 0.0399227502581674921, {0.21460287125915202929}},
           {OrbitKind::S4, 0.055357181543654722095, {0.32233789014227551034}},
           {OrbitKind::S12,
            0.048214285714285714286,
            {0.063661001875017525299, 0.26967233145831580803}},
       }},
      // witherden-vincent/witherden-vincent-n35-d7.txt
      {7,
       {
           {OrbitKind::S1, 0.095485289464130848861, {}},
           {OrbitKind::S4, 0.042329581209967029076, {0.31570114977820279942}},
           {OrbitKind::S6, 0.031896927832857579934, {0.050489822598396368763}},
           {OrbitKind::S12,
            0.0081107708299033415661,
            {0.021265472541483245989, 0.1466388138184849469}},
           {OrbitKind::S12,
            0.03720713072833462137,
            {0.18883383102600104774, 0.047160700360997881044}},
       }},
      // witherden-vincent/witherden-vincent-n46-d8.txt
      {8,
       {
           {OrbitKind::S4, 0.0075252561535401997807, {0.042316543684767281624}},
           {OrbitKind::S4, 0.026426650908408831404, {0.10795272496221084848}},
           {OrbitKind::S4, 0.052031747563738532715, {0.18510948778258657028}},
           {OrbitKind::S4, 0.041763782856934897707, {0.31418170912403899536}},
           {OrbitKind::S6, 0.036280930261308823001, {0.064408671416169794772}},
           {OrbitKind::S12,
            0.0071569028908444331502,
            {0.021433930127130574844, 0.23966807631943052702}},
           {OrbitKind::S12,
            0.015453486150960334814,
            {0.20413933387602912043, 0.0079239539457973532127}},
       }},
      // orbit-search/orbit-search-n59-d9.txt
      {9,
       {
           {OrbitKind::S1, 0.056627331424435451027, {}},
           {OrbitKind::S4, 0.000074544237995276337049, {0.0026256137780426762317}},
           {OrbitKind::S4, 0.0081060191357309239558, {0.045216143400097346369}},
           {OrbitKind::S4, 0.022493209699455855517, {0.16419504848094504514}},
           {OrbitKind::S4, 0.029561911167873199122, {0.32239441832145032649}},
           {OrbitKind::S6, 0.037803678578443197583, {0.11215671794650291934}},
           {OrbitKind::S12,
            0.010009688532420209361,
            {0.033270138139091418201, 0.21486577885765039925}},
           {OrbitKind::S12,
            0.021178881646603569348,
            {0.18237287243634347661, 0.035580267318575905655}},
           {OrbitKind::S12,
            0.0084454181660332499367,
            {0.4586180044620886569, 0.0026256137774295730143}},
       }},
      // orbit-search/orbit-search-n79-d10.txt
      {10,
       {
           {OrbitKind::S1, 0.045744342446789630054, {}},
           {OrbitKind::S4, 0.00055346716868564207782, {0.010638211251437933813}},
           {OrbitKind::S4, 0.01092468847059769422, {0.11422900089056276921}},
           {OrbitKind::S4, 0.025693972060698947718, {0.31273589377082560697}},
           {OrbitKind::S6, 0.00055953733740315898993, {0.016432313689786628482}},
           {OrbitKind::S12,
            0.0061585332282130537542,
            {0.030018728177575208716, 0.12782018682468132107}},
           {OrbitKind::S12,
            0.010445427028362449501,
            {0.034305206188598863068, 0.33305715558157544454}},
           {OrbitKind::S12,
            0.025140755309605840298,
            {0.12345767363800584155, 0.28185872506094552653}},
           {OrbitKind::S12,
            0.01331824037907913148,
            {0.17396983292677239303, 0.022886836789337276292}},
           {OrbitKind::S12,
            0.011787870948811381628,
            {0.40991377504957833642, 0.014698521078267115984}},
       }},
      // worku-hicken-zingg/worku-hicken-zingg-n100-d11.txt
      {11,
       {
           {OrbitKind::S4, 0.0047980245440354301721, {0.11503543031551529228}},
           {OrbitKind::S4, 0.013518865282286349778, {0.14597380858429580181}},
           {OrbitKind::S4, 0.029893957164158091014, {0.29044857081941115389}},
           {OrbitKind::S4, 0.015013807289083110915, {0.32536443496733964236}},
           {OrbitKind::S12,
            0.0016633462570086411609,
            {0.01649025325211226294, 0.076928557367031222406}},
           {OrbitKind::S12,
            0.005724372668907822111,
            {0.026617385934127816133, 0.24781196061746106705}},
           {OrbitKind::S12,
            0.0082876819794306898284,
            {0.11839428886929008675, 0.02576799299588784012}},
           {OrbitKind::S12,
            0.017522905072291630768,
            {0.12314733008008320998, 0.29140175607572248131}},
           {OrbitKind::S12,
            0.0038923230002065664542,
            {0.47068331561156607272, 0.018885974731412140798}},
           {OrbitKind::S24,
            0.012583909797816827859,
            {0.02568310128847053957, 0.14341195151383008505, 0.30228954892882862061}},
       }},
      // worku-hicken-zingg/worku-hicken-zingg-n124-d12.txt
      {12,
       {
           {OrbitKind::S4, 0.00066954828329806817726, {0.017629317325763509424}},
           {OrbitKind::S4, 0.0046411375385239411579, {0.077394651373873422288}},
           {OrbitKind::S4, 0.020079904736330706289, {0.17945332165508091901}},
           {OrbitKind::S4, 0.025714730866053691375, {0.28984713090777772493}},
           {OrbitKind::S6, 0.0057052606320340567436, {0.026822263226441047671}},
           {OrbitKind::S6, 0.020750489869978142035, {0.1039265436776792693}},
           {OrbitKind::S12,
            0.0036167481104662634266,
            {0.021525690048831593774, 0.27113448633107490398}},
           {OrbitKind::S12,
            0.0027270476246241599832,
            {0.023092187957680921734, 0.10811528238250954926}},
           {OrbitKind::S12,
            0.011395439760234351911,
            {0.079057932305732107712, 0.20435717713677050971}},
           {OrbitKind::S12,
            0.0039169126816646381904,
            {0.13386757507154143614, 0.0066996529080571058878}},
           {OrbitKind::S12,
            0.013115131126977489235,
            {0.22662636165771998869, 0.055132011897518197794}},
           {OrbitKind::S12,
            0.0056670845746646615174,
            {0.36875949055475462606, 0.018062866751581873162}},
           {OrbitKind::S24,
            0.0063159935311467670066,
            {0.014104777604125375679, 0.12266917246303737442, 0.32129370085007787378}},
       }},
      // witherden/witherden-n145-d13.txt
      {13,
       {
           {OrbitKind::S1, 0.027909817545077277362, {}},
           {OrbitKind::S4, 0.00066797126602980607763, {0.01830475748619279897}},
           {OrbitKind::S4, 0.019307298608679023068, {0.17901508263002278126}},
           {OrbitKind::S4, 0.0066968089575574080063, {0.32961585375444814701}},
           {OrbitKind::S6, 0.0025366658199614153096, {0.01574108080395255591}},
           {OrbitKind::S6, 0.0085645146236781589377, {0.062306200622718381386}},
           {OrbitKind::S12,
            0.0019633582546351872041,
            {0.01685802508195034297, 0.24966122768071147328}},
           {OrbitKind::S12,
            0.0025267914252938963788,
            {0.023525718244859602976, 0.10234763590487778111}},
           {OrbitKind::S12,
            0.0059936450115461083784,
            {0.069441895049546465147, 0.15254189508030244848}},
           {OrbitKind::S12,
            0.011317403885189328579,
            {0.093700527282147662399, 0.24914221761321528683}},
           {OrbitKind::S12,
            0.0032210831532635021363,
            {0.125885360164042453, 0.0081232940042499605902}},
           {OrbitKind::S12,
            0.010795886453342852088,
            {0.21795527054773767475, 0.028798833628512335582}},
           {OrbitKind::S12,
            0.017511763976330354249,
            {0.35466345547278388496, 0.090658178843814455091}},
           {OrbitKind::S12,
            0.0057765015420767012478,
            {0.41668928765703838516, 0.014566569709145578335}},
           {OrbitKind::S24,
            0.0037298991684952152258,
            {0.011242443361469569299, 0.077946562231807870883, 0.30415843367637258712}},
       }},
      // worku-hicken-zingg/worku-hicken-zingg-n181-d14.txt
      {14,
       {
           {OrbitKind::S1, 0.021786187429353470142, {}},
           {OrbitKind::S4, 0.00073985684780584082646, {0.019791125801885396071}},
           {OrbitKind::S4, 0.0037378353487989104815, {0.06305776012052540137}},
           {OrbitKind::S4, 0.010553972406546270623, {0.11514924129904128617}},
           {OrbitKind::S4, 0.016871209171933570638, {0.18159873639678039769}},
           {OrbitKind::S4, 0.016419607045577693391, {0.30111349869688632072}},
           {OrbitKind::S4, 0.0070836565192979025663, {0.32745879693581585309}},
           {OrbitKind::S6, 0.0050278725569879044206, {0.031298126011348075319}},
           {OrbitKind::S6, 0.016559611505646975272, {0.13659659605738170642}},
           {OrbitKind::S12,
            0.00047638454038970825884,
            {0.008334947181546134815, 0.099279047037334148524}},
           {OrbitKind::S12,
            0.0008924525990598874677,
            {0.008634586265710129231, 0.34933356341161624056}},
           {OrbitKind::S12,
            0.0031494743069013001383,
            {0.026107761797838282174, 0.19538668573848832385}},
           {OrbitKind::S12,
            0.010276447820781493758,
            {0.074714731361831430046, 0.28964859480114859076}},
           {OrbitKind::S12,
            0.0015078402349571342853,
            {0.078482702607672571982, 0.0080593917212044111022}},
           {OrbitKind::S12,
            0.012323052504333154923,
            {0.21920684945387497245, 0.057720782011944019185}},
           {OrbitKind::S12,
            0.0024828977465508071826,
            {0.23943899538928399814, 0.0012754994174812468804}},
           {OrbitKind::S12,
            0.00920228641980130574,
            {0.40971481766084551008, 0.027579898254786565823}},
           {OrbitKind::S24,
            0.002189645498214050453,
            {0.0031215497544511528901, 0.083931082905479734635, 0.32232475151518074294}},
           {OrbitKind::S24,
            0.0037826180335234077369,
            {0.022827969326329152678, 0.11174513501966482807, 0.18156448552305079695}},
       }},
  };
  // NOLINTEND(modernize-use-designated-initializers)
  return Rules;
}

//! The barycentric coordinates of the points of an orbit: the distinct permutations of its
//! pattern, in lexicographic order of the letters.
std::vector<std::array<double, 4>> orbitPoints(const Orbit& orbit) {
  const auto& p = orbit.parameters;
  std::array<int, 4> letters{};
  std::array<double, 4> values{};
  switch (orbit.kind) {
  case OrbitKind::S1:
    letters = {0, 0, 0, 0};
    values = {0.25, 0, 0, 0};
    break;
  case OrbitKind::S4:
    letters = {0, 0, 0, 1};
    values = {p[0], 1 - 3 * p[0], 0, 0};
    break;
  case OrbitKind::S6:
    letters = {0, 0, 1, 1};
    values = {p[0], 0.5 - p[0], 0, 0};
    break;
  case OrbitKind::S12:
    letters = {0, 0, 1, 2};
    values = {p[0], p[1], 1 - 2 * p[0] - p[1], 0};
    break;
  case OrbitKind::S24:
    letters = {0, 1, 2, 3};
    values = {p[0], p[1], p[2], 1 - p[0] - p[1] - p[2]};
    break;
  }
  std::vector<std::array<double, 4>> points;
  do {
    points.push_back(
        {values[letters[0]], values[letters[1]], values[letters[2]], values[letters[3]]});
  } while (std::ranges::next_permutation(letters).found);
  return points;
}

} // namespace

std::pair<std::vector<std::array<double, 3>>, std::vector<double>>
    symmetricTetrahedronRule(std::size_t degree) {
  const auto& all = rules();
  const auto rule =
      std::ranges::find_if(all, [&](const Rule& candidate) { return candidate.degree >= degree; });
  if (rule == all.end()) {
    logError() << "No symmetric tetrahedral quadrature rule of degree" << degree
               << "is available; the highest is" << MaxSymmetricTetrahedronDegree;
  }

  std::pair<std::vector<std::array<double, 3>>, std::vector<double>> result;
  for (const auto& orbit : rule->orbits) {
    for (const auto& lambda : orbitPoints(orbit)) {
      // the vertex (0,0,0) carries lambda[0]
      result.first.push_back({lambda[1], lambda[2], lambda[3]});
      result.second.push_back(orbit.weight / 6.0);
    }
  }
  return result;
}

} // namespace seissol::quadrature
