# download CPM.cmake
file(
  DOWNLOAD
  https://github.com/cpm-cmake/CPM.cmake/releases/download/v0.40.8/CPM.cmake
  ${CMAKE_CURRENT_BINARY_DIR}/cmake/CPM.cmake
  EXPECTED_HASH SHA256=78ba32abdf798bc616bab7c73aac32a17bbd7b06ad9e26a6add69de8f3ae4791
)
include(${CMAKE_CURRENT_BINARY_DIR}/cmake/CPM.cmake)

CPMAddPackage(
  NAME              args
  GITHUB_REPOSITORY Taywee/args
  GIT_TAG           114200a9ad5fe06c8dea76e15d92325695cf3e34 # v6.4.7
  OPTIONS
  "ARGS_BUILD_UNITTESTS OFF"
)

CPMAddPackage(
  NAME              fmt
  GITHUB_REPOSITORY fmtlib/fmt
  GIT_TAG           e69e5f977d458f2650bb346dadf2ad30c5320281 # v10.2.1
  OPTIONS
  "CMAKE_POSITION_INDEPENDENT_CODE ON" # Ensure -fPIC is enabled
)

CPMAddPackage(
  NAME              liteseq
  # fork with the const fix for glibc 2.43 (urbanslug/liteseq#1); back to urbanslug/liteseq once merged
  GITHUB_REPOSITORY AndreaGuarracino/liteseq
  GIT_TAG           7973985b5e987b598a0c58de9cd47c6d00efd113
  OPTIONS
  "LITESEQ_BUILD_EXAMPLE OFF"
  "LITESEQ_ENABLE_TESTING OFF"
)

if (POVU_ENABLE_TESTING)
CPMAddPackage(
  NAME              googletest
  GITHUB_REPOSITORY google/googletest
  GIT_TAG           v1.17.0
  VERSION           1.17.0
  OPTIONS
  "BUILD_GMOCK OFF"
  "INSTALL_GTEST OFF"
  "gtest_force_shared_crt ON"
)
endif()
