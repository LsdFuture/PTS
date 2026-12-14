from conan import ConanFile
from conan.tools.cmake import CMakeDeps, CMakeToolchain


class PtsConan(ConanFile):
    name = "pts"
    version = "0.1.0"
    package_type = "application"
    settings = "os", "compiler", "build_type", "arch"
    def requirements(self):
        self.requires("nlohmann_json/3.12.0")
        self.requires("cli11/2.5.0")
        self.requires("flatbuffers/25.12.19")

    def generate(self):
        CMakeDeps(self).generate()
        CMakeToolchain(self, generator="Ninja").generate()
