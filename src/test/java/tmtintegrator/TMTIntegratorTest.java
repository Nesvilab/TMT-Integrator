/*
 * Licensed under the Apache License, Version 2.0 (the "License");
 * you may not use this file except in compliance with the License.
 * You may obtain a copy of the License at
 *
 *     http://www.apache.org/licenses/LICENSE-2.0
 *
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 */

package tmtintegrator;

import static org.junit.jupiter.api.Assertions.assertEquals;

import java.util.List;
import org.junit.jupiter.api.Test;
import tmtintegrator.pojo.Parameters;

class TMTIntegratorTest {

  @Test
  void globalDataGetsTheModifiedPeptideReport() {
    Parameters param = new Parameters();
    param.modTagSet.add("none");

    assertEquals(List.of(0, 1, 2, 6), TMTIntegrator.allGroupByLevels(0, 2, param));
    assertEquals(List.of(1, 2, 6), TMTIntegrator.allGroupByLevels(1, 2, param)); // geneflag
  }

  @Test
  void ptmDataGetsTheSiteReportsInstead() {
    Parameters param = new Parameters();
    param.modTagSet.add("S(79.9663)");
    param.modAA = "[STY]";

    assertEquals(List.of(0, 1, 2, 3, 4), TMTIntegrator.allGroupByLevels(0, 4, param));
  }

  @Test
  void modTagWithoutSiteProbabilityGetsNoModifiedPeptideReport() {
    Parameters param = new Parameters();
    param.modTagSet.add("S(79.9663)");
    param.modAA = "[STY]";

    assertEquals(List.of(0, 1, 2), TMTIntegrator.allGroupByLevels(0, 2, param));
  }
}
