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

package tmtintegrator.utils;

import tmtintegrator.constants.GroupBy;
import tmtintegrator.pojo.ExtraPsmInfo;
import tmtintegrator.pojo.Index;
import tmtintegrator.pojo.ProteinIndex;
import tmtintegrator.pojo.ReportInfo;
import tmtintegrator.pojo.psm.PsmRecord;

import java.io.BufferedWriter;
import java.io.IOException;
import java.util.HashMap;
import java.util.Map;

/**
 * Maintain all necessary data for the report
 */
public class ReportData {
    private final Map<String, ExtraPsmInfo> extraPsmInfoMap; // <peptide sequence, extra psm info>
    private final Map<String, ExtraPsmInfo> proteinMap; // <protein, extra psm info>

    public ReportData() {
        extraPsmInfoMap = new HashMap<>();
        proteinMap = new HashMap<>();
    }

    /**
     * Information that will be used in the report from psm.tsv
     * - protein
     * - protein ID
     * - Entry Name
     * - Gene
     * - Protein Description
     * - Mapped Genes
     * - Mapped Proteins
     *
     * @param fields one psm line
     * @param index  index of the fields
     */
    public void updateExtraPsmInfo(String[] fields, Index index) {
        updateExtraPsmInfoMap(fields, index);
        updateProteinMap(fields, index);
    }

    public void updateExtraProteinInfo(String[] fields, ProteinIndex index) {
        String proteinId = fields[index.proteinIDIdx];
        ExtraPsmInfo extraPsmInfo = proteinMap.computeIfAbsent(proteinId, k -> new ExtraPsmInfo());

        extraPsmInfo.setOrganism(fields[index.organismIdx].trim());

        // indistinguishable Proteins may be empty in protein.tsv
        if (fields.length > index.indistinguishableProteinsIdx) {
            extraPsmInfo.setIndistinguishableProteins(fields[index.indistinguishableProteinsIdx]);
        } else {
            extraPsmInfo.setIndistinguishableProteins("");
        }
    }

    /**
     * @param psmCount number of PSMs in the row's group, written as Spectrum Number in the peptide-level and site-level reports
     */
    public void writeReportInfo(BufferedWriter writer, String infoString, GroupBy groupBy, int psmCount) throws IOException {
        String[] parts = infoString.split("\t", -1); // keep an empty trailing Assigned Modifications
        // extract report info
        ReportInfo reportInfo = new ReportInfo(parts, groupBy);

        // propagate extra info from original psm file
        if (groupBy == GroupBy.PROTEIN_ID) {
            reportInfo.propagateExtraInfoProtein(proteinMap, writer);
        } else if (groupBy == GroupBy.MODIFIED_PEPTIDE) {
            reportInfo.propagateExtraInfo(extraPsmInfoMap, writer, parts[parts.length - 1], psmCount);
        } else {
            reportInfo.propagateExtraInfo(extraPsmInfoMap, writer, null, psmCount);
        }
    }

    /**
     * Populate extra report columns from companion psm.tsv for hyperplexing.
     * Always overwrites extra fields since psm_pair.tsv lacks these columns.
     */
    public void updateExtraColumnsFromCompanionPsm(String[] fields, Index index) {
        String peptide = PsmRecord.stripBracketMods(fields[index.pepcIndex]);
        ExtraPsmInfo extraPsmInfo = extraPsmInfoMap.computeIfAbsent(peptide, k -> new ExtraPsmInfo());
        extraPsmInfo.setEntryName(getFieldOrEmpty(fields, index.entryNameIndex));
        extraPsmInfo.setProteinDesc(getFieldOrEmpty(fields, index.proteinDescIndex));
        extraPsmInfo.setMappedGenes(getFieldOrEmpty(fields, index.mapGeneIndex));
        extraPsmInfo.setMappedProteins(getFieldOrEmpty(fields, index.mappedProteinsIndex));
    }

    // region helper methods
    private void updateExtraPsmInfoMap(String[] fields, Index index) {
        String peptide = PsmRecord.stripBracketMods(fields[index.pepcIndex]);
        ExtraPsmInfo extraPsmInfo = extraPsmInfoMap.computeIfAbsent(peptide, k -> new ExtraPsmInfo());

        if (extraPsmInfo.getProtein() == null) {
            // Only update from the first PSM of the peptide
            extraPsmInfo.setProtein(fields[index.proteincIndex]);
            extraPsmInfo.setEntryName(getFieldOrEmpty(fields, index.entryNameIndex));
            extraPsmInfo.setGene(fields[index.genecIndex]);
            extraPsmInfo.setProteinDesc(getFieldOrEmpty(fields, index.proteinDescIndex));
            extraPsmInfo.setMappedGenes(getFieldOrEmpty(fields, index.mapGeneIndex));
            extraPsmInfo.setMappedProteins(getFieldOrEmpty(fields, index.mappedProteinsIndex));
        }
    }

    private static String getFieldOrEmpty(String[] fields, int index) {
        return index >= 0 && index < fields.length ? fields[index] : "";
    }

    private void updateProteinMap(String[] fields, Index index) {
        String proteinId = fields[index.proteinIDcIndex];
        ExtraPsmInfo extraPsmInfo = proteinMap.computeIfAbsent(proteinId, k -> new ExtraPsmInfo());

        // Assume these fields are unique for each protein ID
        extraPsmInfo.setProtein(fields[index.proteincIndex]);
        extraPsmInfo.setEntryName(getFieldOrEmpty(fields, index.entryNameIndex));
        extraPsmInfo.setGene(fields[index.genecIndex]);
        extraPsmInfo.setProteinDesc(getFieldOrEmpty(fields, index.proteinDescIndex));
    }
    // endregion
}
