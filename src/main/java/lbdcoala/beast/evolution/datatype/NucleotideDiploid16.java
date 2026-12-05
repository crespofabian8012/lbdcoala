package lbdcoala.beast.evolution.datatype;

import beast.base.core.Description;
import beast.base.evolution.datatype.DataType;

/**
 * Phased diploid nucleotide data type for GT16 model.
 * 16 unambiguous states: AA=0, AC=1, AG=2, AT=3, CA=4, CC=5, CG=6, CT=7,
 *                        GA=8, GC=9, GG=10, GT=11, TA=12, TC=13, TG=14, TT=15
 * Plus 6 unphased ambiguity codes, gap, and missing.
 * Encoded as hex digits 0-9, A-F, then MRWSYK for unphased heterozygotes.
 *
 * Reference: Chen K. et al. (2022). Mol Biol Evol 39.
 */
@Description("Phased diploid nucleotide data type for single-cell cancer sequencing (GT16 model)")
public class NucleotideDiploid16 extends DataType.Base {

    int[][] x = {
            {0},  // AA = 0
            {1},  // AC = 1
            {2},  // AG = 2
            {3},  // AT = 3
            {4},  // CA = 4
            {5},  // CC = 5
            {6},  // CG = 6
            {7},  // CT = 7
            {8},  // GA = 8
            {9},  // GC = 9
            {10}, // GG = A (hex)
            {11}, // GT = B
            {12}, // TA = C
            {13}, // TC = D
            {14}, // TG = E
            {15}, // TT = F
            {1, 4},   // AC or CA (unphased) = M
            {2, 8},   // AG or GA (unphased) = R
            {3, 12},  // AT or TA (unphased) = W
            {6, 9},   // CG or GC (unphased) = S
            {7, 13},  // CT or TC (unphased) = Y
            {11, 14}, // GT or TG (unphased) = K
            {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15}, // gap -
            {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15}  // missing ?
    };

    public NucleotideDiploid16() {
        stateCount = 16;
        mapCodeToStateSet = x;
        codeLength = 1;
        codeMap = "0123456789ABCDEFMRWSYK" + GAP_CHAR + MISSING_CHAR;
    }

    @Override
    public String getTypeDescription() {
        return "nucleotideDiploid16";
    }
}
