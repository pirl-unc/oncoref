# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

__version__ = "1.67.11"

# Derived reference bundle version (per-cohort percentile + representative shards).
# Bump when derived reference artifacts change; pins the bundle filename, GitHub-release
# tag (data-v<DATA_VERSION>), and on-disk bundle cache directory. Decoupled from
# __version__ so code-only releases reuse the last uploaded bundle.
# Full release history: docs/data-bundle-history.md.
DATA_VERSION = "5.23.32"

# Per-cohort raw source-matrix release version (oncoref.source_matrices).
# Bump only when a cohort's raw source matrix changes; pins the source-v<SOURCE_MATRIX_VERSION>
# release tag and raw source-matrix cache without orphaning cached raw matrices on derived bumps.
SOURCE_MATRIX_VERSION = "5.22.16"

version_string = f"v{__version__}"


def print_version():
    print(version_string)


if __name__ == "__main__":
    print_version()
