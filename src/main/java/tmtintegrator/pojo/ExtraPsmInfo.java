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

package tmtintegrator.pojo;

public class ExtraPsmInfo {
    // region psm.tsv columns
    private String protein;
    private String entryName;
    private String gene;
    private String proteinDesc;
    private String mappedGenes;
    private String mappedProteins;
    // endregion

    // region protein.tsv columns
    private String organism;
    private String indistinguishableProteins;
    // endregion

    // region getters and setters
    public String getProtein() {
        return protein;
    }

    public void setProtein(String protein) {
        this.protein = protein;
    }

    public String getEntryName() {
        return entryName;
    }

    public void setEntryName(String entryName) {
        this.entryName = entryName;
    }

    public String getGene() {
        return gene;
    }

    public void setGene(String gene) {
        this.gene = gene;
    }

    public String getProteinDesc() {
        return proteinDesc;
    }

    public void setProteinDesc(String proteinDesc) {
        this.proteinDesc = proteinDesc;
    }

    public String getMappedGenes() {
        return mappedGenes;
    }

    public void setMappedGenes(String mappedGenes) {
        this.mappedGenes = mappedGenes;
    }

    public String getMappedProteins() {
        return mappedProteins;
    }

    public void setMappedProteins(String mappedProteins) {
        this.mappedProteins = mappedProteins;
    }

    public String getOrganism() {
        return organism;
    }

    public void setOrganism(String organism) {
        this.organism = organism;
    }

    public String getIndistinguishableProteins() {
        return indistinguishableProteins;
    }

    public void setIndistinguishableProteins(String indistinguishableProteins) {
        this.indistinguishableProteins = indistinguishableProteins;
    }

    // endregion
}
