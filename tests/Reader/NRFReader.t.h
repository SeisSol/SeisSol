// SPDX-FileCopyrightText: 2020 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "SlipRatesData.h"
#include "SourceTerm/NRF.h"
#include "SourceTerm/NRFReader.h"
#include "TestHelper.h"

#include <array>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <hdf5.h>
#include <iterator>
#include <string>
#include <utils/logger.h>
#include <vector>

// an error ends the process, so that its check runs in a child; Windows has no fork()
#ifndef _WIN32
#include <sys/wait.h>
#include <unistd.h>
#endif

namespace seissol::unit_test {

namespace nrfreadertest {

struct Vector3 {
  double z;
  double y;
  double x;
};

inline Vector3 vector3(double x, double y, double z) { return {.z = z, .y = y, .x = x}; }

// the members in another order than in the files of rconv, and some in single precision
struct Subfault {
  Vector3 normal;
  Vector3 tan2;
  Vector3 tan1;
  float area;
  float mu;
  double timestep;
  double tinit;
};

/// Closes what HDF5 opened; the calls below are written as in C.
class Handle {
  public:
  using Close = herr_t (*)(hid_t);
  Handle(hid_t id, Close close) : id_(id), close_(close) { REQUIRE(id >= 0); }
  ~Handle() { close_(id_); }
  Handle(const Handle&) = delete;
  Handle(Handle&&) = delete;
  Handle& operator=(const Handle&) = delete;
  Handle& operator=(Handle&&) = delete;
  [[nodiscard]] hid_t id() const { return id_; }

  private:
  hid_t id_;
  Close close_;
};

inline void
    write(hid_t file, const char* name, hid_t type, std::vector<hsize_t> shape, const void* data) {
  const Handle space(H5Screate_simple(static_cast<int>(shape.size()), shape.data(), nullptr),
                     H5Sclose);
  const Handle dataset(
      H5Dcreate2(file, name, type, space.id(), H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT), H5Dclose);
  if (data != nullptr) {
    REQUIRE(H5Dwrite(dataset.id(), type, H5S_ALL, H5S_ALL, H5P_DEFAULT, data) >= 0);
  }
}

/// two sources, in the newest format that the library knows
inline void writeSources(const std::string& name) {
  const Handle access(H5Pcreate(H5P_FILE_ACCESS), H5Pclose);
  REQUIRE(H5Pset_libver_bounds(access.id(), H5F_LIBVER_LATEST, H5F_LIBVER_LATEST) >= 0);
  const Handle file(H5Fcreate(name.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, access.id()), H5Fclose);

  const Handle vector3Type(H5Tcreate(H5T_COMPOUND, sizeof(Vector3)), H5Tclose);
  H5Tinsert(vector3Type.id(), "z", offsetof(Vector3, z), H5T_NATIVE_DOUBLE);
  H5Tinsert(vector3Type.id(), "y", offsetof(Vector3, y), H5T_NATIVE_DOUBLE);
  H5Tinsert(vector3Type.id(), "x", offsetof(Vector3, x), H5T_NATIVE_DOUBLE);

  const Handle subfaultType(H5Tcreate(H5T_COMPOUND, sizeof(Subfault)), H5Tclose);
  H5Tinsert(subfaultType.id(), "normal", offsetof(Subfault, normal), vector3Type.id());
  H5Tinsert(subfaultType.id(), "tan2", offsetof(Subfault, tan2), vector3Type.id());
  H5Tinsert(subfaultType.id(), "tan1", offsetof(Subfault, tan1), vector3Type.id());
  H5Tinsert(subfaultType.id(), "area", offsetof(Subfault, area), H5T_NATIVE_FLOAT);
  H5Tinsert(subfaultType.id(), "mu", offsetof(Subfault, mu), H5T_NATIVE_FLOAT);
  H5Tinsert(subfaultType.id(), "timestep", offsetof(Subfault, timestep), H5T_NATIVE_DOUBLE);
  H5Tinsert(subfaultType.id(), "tinit", offsetof(Subfault, tinit), H5T_NATIVE_DOUBLE);

  const std::vector<Vector3> centres{vector3(1, 2, 3), vector3(4, 5, 6)};
  const std::vector<Subfault> subfaults{{.normal = vector3(0.1, 0.2, 0.3),
                                         .tan2 = vector3(0.4, 0.5, 0.6),
                                         .tan1 = vector3(0.7, 0.8, 0.9),
                                         .area = 1.5F,
                                         .mu = 2.5F,
                                         .timestep = 0.25,
                                         .tinit = 7.125},
                                        {.normal = vector3(1.1, 1.2, 1.3),
                                         .tan2 = vector3(1.4, 1.5, 1.6),
                                         .tan1 = vector3(1.7, 1.8, 1.9),
                                         .area = 3.5F,
                                         .mu = 4.5F,
                                         .timestep = 0.125,
                                         .tinit = 9.0625}};
  // the first source has two samples along the first direction and none along the second one, the
  // second source three and one; there are none along the third direction
  const std::vector<unsigned> offsets{0, 0, 0, 2, 0, 0, 5, 1, 0};
  const std::vector<double> sliprates1{0.5, 0.75, 1.5, 1.75, 2.5};
  const std::vector<float> sliprates2{8.5F};

  write(file.id(), "centres", vector3Type.id(), {centres.size()}, centres.data());
  write(file.id(), "subfaults", subfaultType.id(), {subfaults.size()}, subfaults.data());
  write(file.id(), "sroffsets", H5T_NATIVE_UINT, {offsets.size() / 3, 3}, offsets.data());
  write(file.id(), "sliprates1", H5T_NATIVE_DOUBLE, {sliprates1.size()}, sliprates1.data());
  write(file.id(), "sliprates2", H5T_NATIVE_FLOAT, {sliprates2.size()}, sliprates2.data());
  write(file.id(), "sliprates3", H5T_NATIVE_DOUBLE, {0}, nullptr);
}

/// two sources whose parts fit together
inline sourceterm::NRF validSources() {
  sourceterm::NRF nrf;
  nrf.centres.resize(2);
  nrf.subfaults.resize(2);
  nrf.sroffsets = {{0, 0, 0}, {2, 0, 0}, {5, 1, 0}};
  nrf.sliprates[0].resize(5);
  nrf.sliprates[1].resize(1);
  return nrf;
}

#ifndef _WIN32
/// the error of the check, or nothing if there is none
inline std::string errorOf(const sourceterm::NRF& nrf) {
  const auto directory = createTemporaryDirectory("seissolnrf");
  const auto log = directory + "/error.txt";
  // what is still buffered would be written by both processes
  static_cast<void>(std::fflush(nullptr));
  const pid_t child = fork();
  if (child == 0) {
    // the error reaches the parent through a file, and not the console as well (a cast to void
    // does not keep GCC from warning about the unused result)
    [[maybe_unused]] const auto* const quiet = std::freopen("/dev/null", "w", stderr);
    utils::Logger::setAbortHandler([&log](const utils::LogRecord& record) {
      std::ofstream(log) << record.message();
      std::_Exit(3);
    });
    sourceterm::checkNRF(nrf, "sources.nrf");
    std::_Exit(0);
  }
  int status = 0;
  REQUIRE(waitpid(child, &status, 0) == child);
  REQUIRE(WIFEXITED(status));
  std::ifstream stream(log);
  const std::string message{std::istreambuf_iterator<char>(stream),
                            std::istreambuf_iterator<char>()};
  CHECK(WEXITSTATUS(status) == (message.empty() ? 0 : 3));
  std::filesystem::remove_all(directory);
  return message;
}
#endif

} // namespace nrfreadertest

TEST_CASE("NRF Reader" * doctest::test_suite("reader")) {
  seissol::sourceterm::NRF nrf;
  seissol::sourceterm::readNRF(tpath("Testing/source_loh.nrf").c_str(), nrf);

  CHECK(nrf.centres[0](0) == AbsApprox(0.0));
  CHECK(nrf.centres[0](1) == AbsApprox(0.0));
  CHECK(nrf.centres[0](2) == AbsApprox(2000.0));

  CHECK(nrf.subfaults[0].tan1(0) == AbsApprox(0.0));
  CHECK(nrf.subfaults[0].tan1(1) == AbsApprox(1.0));
  CHECK(nrf.subfaults[0].tan1(2) == AbsApprox(0.0));

  CHECK(nrf.subfaults[0].tan2(0) == AbsApprox(0.0));
  CHECK(nrf.subfaults[0].tan2(1) == AbsApprox(0.0));
  CHECK(nrf.subfaults[0].tan2(2) == AbsApprox(1.0));

  CHECK(nrf.subfaults[0].normal(0) == AbsApprox(1.0));
  CHECK(nrf.subfaults[0].normal(1) == AbsApprox(0.0));
  CHECK(nrf.subfaults[0].normal(2) == AbsApprox(0.0));

  CHECK(nrf.subfaults[0].area == AbsApprox(3.0866008336686616479e+07));
  CHECK(nrf.subfaults[0].tinit == AbsApprox(0.0));
  CHECK(nrf.subfaults[0].timestep == AbsApprox(0.0002));
  CHECK(nrf.subfaults[0].mu == AbsApprox(0.0));

  CHECK(nrf.size() == 1);
  CHECK(nrf.subfaults.size() == nrf.centres.size());
  CHECK(nrf.centres.size() + 1 == nrf.sroffsets.size());

  for (size_t dim = 0; dim < 3; dim++) {
    for (unsigned i = 0;
         i < std::min(static_cast<size_t>(nrf.sroffsets[1][dim]) - nrf.sroffsets[0][dim],
                      SlipRates[dim].size());
         i++) {
      // NRF File is in cm
      CHECK(nrf.sliprates[dim][i] == AbsApprox(SlipRates[dim][i] / 100));
    }
  }
}

TEST_CASE("The NRF reader finds the members of the sources by their names" *
          doctest::test_suite("reader")) {
  using namespace nrfreadertest;
  const auto directory = createTemporaryDirectory("seissolnrf");
  const auto file = directory + "/sources.nrf";
  writeSources(file);

  sourceterm::NRF nrf;
  sourceterm::readNRF(file.c_str(), nrf);
  std::filesystem::remove_all(directory);

  REQUIRE(nrf.size() == 2);
  CHECK(nrf.centres[0] == Eigen::Vector3d(1, 2, 3));
  CHECK(nrf.centres[1] == Eigen::Vector3d(4, 5, 6));

  REQUIRE(nrf.subfaults.size() == 2);
  CHECK(nrf.subfaults[0].tinit == 7.125);
  CHECK(nrf.subfaults[0].timestep == 0.25);
  CHECK(nrf.subfaults[0].mu == 2.5);
  CHECK(nrf.subfaults[0].area == 1.5);
  CHECK(nrf.subfaults[0].tan1 == Eigen::Vector3d(0.7, 0.8, 0.9));
  CHECK(nrf.subfaults[0].tan2 == Eigen::Vector3d(0.4, 0.5, 0.6));
  CHECK(nrf.subfaults[0].normal == Eigen::Vector3d(0.1, 0.2, 0.3));
  CHECK(nrf.subfaults[1].tinit == 9.0625);
  CHECK(nrf.subfaults[1].timestep == 0.125);
  CHECK(nrf.subfaults[1].mu == 4.5);
  CHECK(nrf.subfaults[1].area == 3.5);
  CHECK(nrf.subfaults[1].tan1 == Eigen::Vector3d(1.7, 1.8, 1.9));
  CHECK(nrf.subfaults[1].tan2 == Eigen::Vector3d(1.4, 1.5, 1.6));
  CHECK(nrf.subfaults[1].normal == Eigen::Vector3d(1.1, 1.2, 1.3));

  const std::vector<sourceterm::Offsets> offsets{{0, 0, 0}, {2, 0, 0}, {5, 1, 0}};
  CHECK(nrf.sroffsets == offsets);
  CHECK(nrf.sliprates[0] == std::vector<double>{0.5, 0.75, 1.5, 1.75, 2.5});
  CHECK(nrf.sliprates[1] == std::vector<double>{8.5});
  CHECK(nrf.sliprates[2].empty());
}

#ifndef _WIN32
TEST_CASE("NRF sources whose parts do not fit together end the program" *
          doctest::test_suite("reader")) {
  using namespace nrfreadertest;
  const auto contains = [](const std::string& text, const std::string& part) {
    return text.find(part) != std::string::npos;
  };
  auto nrf = validSources();
  CHECK(errorOf(nrf).empty());

  SUBCASE("a subfault too few") {
    nrf.subfaults.pop_back();
    CHECK(contains(errorOf(nrf), "holds 2 centres, but 1 subfaults"));
  }
  SUBCASE("a row of offsets too few") {
    nrf.sroffsets.pop_back();
    CHECK(contains(errorOf(nrf), "needs 3 rows of slip rate offsets"));
  }
  SUBCASE("offsets that decrease") {
    nrf.sroffsets[1][1] = 2;
    CHECK(contains(errorOf(nrf), "decrease from row 1 to row 2 in direction 2"));
  }
  SUBCASE("offsets beyond the samples") {
    nrf.sroffsets[2][0] = 6;
    CHECK(contains(errorOf(nrf), "holds 5 slip rate samples in direction 1 but offsets up to 6"));
  }
}
#endif

} // namespace seissol::unit_test
