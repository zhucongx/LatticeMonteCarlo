#include "KineticMcFirstSerial.h"
#include "Traverse.h"
#include "cfg/test/TemporaryPath.hpp"
#include "pred/test/SyntheticClusterModel.hpp"
#include "pred/test/SyntheticModel.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <gtest/gtest.h>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace ansys {
namespace {
// The analysis reads the log and the configurations of a run from the working directory.
class WorkingDirectory {
 public:
  explicit WorkingDirectory(const std::filesystem::path &directory)
      : previous_(std::filesystem::current_path()) {
    std::filesystem::create_directories(directory);
    std::filesystem::current_path(directory);
  }
  WorkingDirectory(const WorkingDirectory &) = delete;
  WorkingDirectory &operator=(const WorkingDirectory &) = delete;
  ~WorkingDirectory() {
    std::filesystem::current_path(previous_);
  }

 private:
  const std::filesystem::path previous_;
};

// The header and the rows of a tab-separated file.
std::pair<std::vector<std::string>, std::vector<std::vector<std::string>>> ReadTable(
    const std::filesystem::path &filename) {
  std::ifstream ifs(filename);
  const auto split = [](const std::string &line) {
    std::vector<std::string> columns;
    std::istringstream line_stream(line);
    for (std::string column; std::getline(line_stream, column, '\t');) {
      columns.push_back(column);
    }
    return columns;
  };
  std::string line;
  std::getline(ifs, line);
  const auto header = split(line);
  std::vector<std::vector<std::string>> rows;
  while (std::getline(ifs, line)) {
    rows.push_back(split(line));
  }
  return {header, rows};
}
}    // namespace

class TraverseTest : public ::testing::Test {
 protected:
  static void SetUpTestSuite() {
    temporary_directory_ = std::make_unique<test::TemporaryDirectory>();
    directory_ = temporary_directory_->GetPath();
    model_filename_ = pred::WriteModel(directory_ / "model.json", pred::test2::MakeRandomModel(71));
    // A short run that leaves its log and three configurations behind.
    const WorkingDirectory working_directory(directory_ / "run");
    mc::KineticMcFirstSerial(pred::MakeTestAlloy(), 10, 100, 200, 0, 0, 0, 0, 600, pred::TestElementSet(),
                             model_filename_, "", false, false, 3)
        .Simulate();
  }

  static void TearDownTestSuite() {
    temporary_directory_.reset();
  }

  static inline std::unique_ptr<test::TemporaryDirectory> temporary_directory_{};
  static inline std::filesystem::path directory_{};
  static inline std::string model_filename_{};
};

TEST_F(TraverseTest, AnalysesTheFramesOfAKineticMcRun) {
  const WorkingDirectory working_directory(directory_ / "run");
  const Traverse traverse(0, 100, Element("Al"), pred::TestElementSet(), 3, 3, 500, model_filename_, "kinetic_mc",
                          "config");
  traverse.RunAnsys();
  const auto [frame_header, frames] = ReadTable("ansys_frame_log.txt");
  ASSERT_EQ(frames.size(), 3u);
  const auto [header, clusters] = ReadTable("ansys_cluster_log.txt");
  ASSERT_FALSE(clusters.empty());
  // The energies from the models are finite numbers. (Columns that average over the sites far from a cluster are
  // empty in a box this small.)
  for (const std::string column : {"cluster_energy", "vacancy_profile_energy", "vacancy_binding_energy",
                                   "markov_escape_time", "barrier_mean_in"}) {
    const auto it = std::find(header.begin(), header.end(), column);
    ASSERT_NE(it, header.end()) << column;
    const auto index = static_cast<size_t>(it - header.begin());
    for (const auto &row : clusters) {
      ASSERT_TRUE(std::isfinite(std::stod(row.at(index)))) << column << " in step " << row.at(0);
    }
  }
}

// The analysis puts each element of element_set on the sites of a frame, so the model has to know all of them.
TEST_F(TraverseTest, ElementsThatTheModelDoesNotKnowAreRejected) {
  const WorkingDirectory working_directory(directory_ / "run");
  const std::set<Element> element_set{Element("Al"), Element("Mg"), Element("Sn"), Element("Zn")};
  EXPECT_THROW(Traverse(0, 100, Element("Al"), element_set, 3, 3, 500, model_filename_, "kinetic_mc", "config"),
               std::runtime_error);
}
}    // namespace ansys
