/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.List;
import java.util.regex.Pattern;

/**
 * Monoisotopic m/z for existing P144 MaxQuant 1.6.14.0 msms.txt matches (PRIDE PXD057390).
 * The profile, not the measured peaks, supplies the fixed labels. No peak selection or search.
 */
final class MaxQuantFragments {
    private MaxQuantFragments() {}

    // Neutral isotopes: https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl?ele=H
    // and the corresponding C, N, O and S tables. Proton: NIST CODATA 2022, proton mass in u.
    private static final double H = 1.00782503223, C = 12, N = 14.00307400443;
    private static final double O = 15.99491461957, S = 31.9720711744;
    private static final double C13 = 13.00335483507, N15 = 15.00010889888;
    private static final double PROTON = 1.0072764665789;
    private static final double WATER = 2*H + O, AMMONIA = N + 3*H, CO = C + O;

    // P144 mqpar.xml and the compositions in https://www.unimod.org/modifications_view.php?editid1=737
    // (TMT10plex representative tag), 4 (carbamidomethyl), 1 (acetyl), 35 (Met + O, loss CH4OS).
    private static final double TMT = 20*H + 8*C + 4*C13 + N + N15 + 2*O;
    private static final double CAM = 2*C + 3*H + N + O, ACETYL = 2*C + 2*H + O;
    private static final double CH4OS = C + 4*H + O + S;
    private static final String N_ACETYL = "(Acetyl (Protein N-term))";
    private static final String OXIDATION = "(Oxidation (M))";
    private static final Pattern MATCH = Pattern.compile("([a-z])([0-9]+)(\\*|-H2O|-NH3)?(?:\\(([0-9]+)\\+\\))?");

    // Residue formulas (no terminal groups): https://www.matrixscience.com/help/aa_help.html
    private static double residue(char aa) throws IOException {
        return switch (aa) {
            case 'A' -> 3*C + 5*H + N + O;
            case 'R' -> 6*C + 12*H + 4*N + O;
            case 'N' -> 4*C + 6*H + 2*N + 2*O;
            case 'D' -> 4*C + 5*H + N + 3*O;
            case 'C' -> 3*C + 5*H + N + O + S + CAM;
            case 'E' -> 5*C + 7*H + N + 3*O;
            case 'Q' -> 5*C + 8*H + 2*N + 2*O;
            case 'G' -> 2*C + 3*H + N + O;
            case 'H' -> 6*C + 7*H + 3*N + O;
            case 'I', 'L' -> 6*C + 11*H + N + O;
            case 'K' -> 6*C + 12*H + 2*N + O + TMT;
            case 'M' -> 5*C + 9*H + N + O + S;
            case 'F' -> 9*C + 9*H + N + O;
            case 'P' -> 5*C + 7*H + N + O;
            case 'S' -> 3*C + 5*H + N + 2*O;
            case 'T' -> 4*C + 7*H + N + 2*O;
            case 'W' -> 11*C + 10*H + 2*N + O;
            case 'Y' -> 9*C + 9*H + N + 2*O;
            case 'V' -> 5*C + 9*H + N + O;
            default -> throw new IOException("Unsupported P144 residue " + aa);
        };
    }

    static Peptide parse(String sequence, String modifiedSequence, int charge, String neutralLossLevel)
            throws IOException {
        if (charge < 1 || charge > 7) throw new IOException("Expected P144 precursor charge in [1,7]");
        if (sequence == null || sequence.length() < 2) throw new IOException("Expected a peptide sequence");
        if (modifiedSequence == null || !modifiedSequence.startsWith("_") || !modifiedSequence.endsWith("_"))
            throw new IOException("Expected underscores around Modified sequence");
        if (neutralLossLevel == null || neutralLossLevel.isBlank())
            throw new IOException("Missing Neutral loss level");

        boolean acetyl = modifiedSequence.startsWith(N_ACETYL, 1);
        int offset = 1 + (acetyl ? N_ACETYL.length() : 0);
        double[] mass = new double[sequence.length()+1];
        int[] oxidation = new int[mass.length];
        for (int i=0; i<sequence.length(); i++) {
            char aa = sequence.charAt(i);
            if (offset >= modifiedSequence.length()-1 || modifiedSequence.charAt(offset++) != aa)
                throw new IOException("Sequence and Modified sequence disagree at residue " + (i+1)
                        + " or contain an unsupported modification");
            boolean oxidized = modifiedSequence.startsWith(OXIDATION, offset);
            if (oxidized) {
                if (aa != 'M') throw new IOException("Oxidation (M) requires a methionine");
                offset += OXIDATION.length();
            }
            mass[i+1] = mass[i] + residue(aa) + (oxidized ? O : 0);
            oxidation[i+1] = oxidation[i] + (oxidized ? 1 : 0);
        }
        if (offset != modifiedSequence.length()-1)
            throw new IOException("Unexpected modification or additional residues in Modified sequence");
        return new Peptide(mass, oxidation, acetyl, charge, neutralLossLevel);
    }

    /** Unranked export interpretations. Neither is admitted as a unique mass. */
    record Hypothesis(String label, double mass) {}

    /** Masses are m/z. A zero charge means the annotation grammar was not recognized. */
    record Ion(String status, double mass, int charge, List<Hypothesis> hypotheses) {
        boolean supported() { return status.equals("OK"); }

        private static Ion skip(String status, int charge) {
            return new Ion(status, Double.NaN, charge, List.of());
        }
    }

    static final class Peptide {
        private final double[] prefix;
        private final int[] oxidations;
        private final boolean acetyl;
        private final int precursorCharge;
        private final String lossLevel;

        private Peptide(double[] prefix, int[] oxidations, boolean acetyl, int charge, String lossLevel) {
            this.prefix = prefix;
            this.oxidations = oxidations;
            this.acetyl = acetyl;
            this.precursorCharge = charge;
            this.lossLevel = lossLevel;
        }

        private static int positive(String digits, String field) throws IOException {
            if (digits.charAt(0) == '0') throw new IOException("Invalid fragment " + field);
            try {
                return Integer.parseInt(digits);
            } catch (NumberFormatException e) {
                throw new IOException("Out-of-range fragment " + field, e);
            }
        }

        Ion calculate(String ion) throws IOException {
            if (ion == null || ion.isBlank() || !ion.equals(ion.strip()) || ion.indexOf(';') >= 0)
                throw new IOException("Expected one nonempty fragment annotation");
            var match = MATCH.matcher(ion);
            if (!match.matches()) return Ion.skip("UNSUPPORTED_ANNOTATION", 0);
            int number = positive(match.group(2), "ordinal");
            int charge = match.group(4) == null ? 1 : positive(match.group(4), "charge");
            if (charge > precursorCharge) throw new IOException("Fragment charge exceeds precursor charge");
            char series = ion.charAt(0);
            if (series != 'a' && series != 'b' && series != 'y')
                return Ion.skip("UNSUPPORTED_SERIES", charge);
            int length = prefix.length-1;
            if (number >= length) throw new IOException("Fragment ordinal must be less than peptide length");

            // a/b/y formulas: https://www.matrixscience.com/help/fragmentation_help.html
            // Loss syntax is specific to this MaxQuant export, not Mascot notation.
            boolean y = series == 'y';
            int start = y ? length-number : 0;
            int end = start+number;
            boolean hasOx = oxidations[end] > oxidations[start];
            boolean hasAc = !y && acetyl;
            double neutral = prefix[end] - prefix[start] + (y ? WATER : hasAc ? ACETYL : TMT);
            if (series == 'a') neutral -= CO;
            String loss = match.group(3);
            boolean ambiguousLoss = false;
            if (loss != null) {
                if (loss.equals("*") && !hasOx) return Ion.skip("STAR_WITHOUT_OXIDIZED_M", charge);
                if (hasOx && !lossLevel.equals("None") && !lossLevel.equals("Once"))
                    return Ion.skip("UNSUPPORTED_LOSS_LEVEL", charge);
                if (loss.equals("*")) {
                    if (lossLevel.equals("None")) return Ion.skip("STAR_WITHOUT_LOSS_LEVEL", charge);
                    neutral -= CH4OS;
                } else {
                    neutral -= loss.equals("-H2O") ? WATER : AMMONIA;
                    // PXD057390 msms id 52 has two y3-NH3 and two y9-H2O annotations.
                    // The row-level flag cannot distinguish the additional loss per peak.
                    ambiguousLoss = hasOx && lossLevel.equals("Once");
                }
            }
            double mz = neutral / charge + PROTON;
            if (!hasAc && !ambiguousLoss) return new Ion("OK", mz, charge, List.of());

            // Acetyl blocks the amine. The profile also specifies an N-terminal label.
            // Keep both bookkeeping conventions separate; adding a profile tag is not
            // evidence that an acetylated alpha amine was chemically double labeled.
            double tag = TMT / charge, sulfoxide = CH4OS / charge;
            if (hasAc && ambiguousLoss)
                return new Ion("AMBIGUOUS_NTERM_AND_OXIDIZED_LOSS", Double.NaN, charge, List.of(
                        new Hypothesis("ACETYL_ONLY_EXPLICIT_LOSS_ONLY", mz),
                        new Hypothesis("ACETYL_ONLY_WITH_CH4OS", mz-sulfoxide),
                        new Hypothesis("ACETYL_PLUS_PROFILE_TAG_EXPLICIT_LOSS_ONLY", mz+tag),
                        new Hypothesis("ACETYL_PLUS_PROFILE_TAG_WITH_CH4OS", mz+tag-sulfoxide)));
            if (hasAc)
                return new Ion("AMBIGUOUS_NTERM_LABEL", Double.NaN, charge, List.of(
                        new Hypothesis("ACETYL_ONLY", mz),
                        new Hypothesis("ACETYL_PLUS_PROFILE_TAG", mz+tag)));
            return new Ion("AMBIGUOUS_OXIDIZED_LOSS", Double.NaN, charge, List.of(
                    new Hypothesis("EXPLICIT_LOSS_ONLY", mz),
                    new Hypothesis("WITH_CH4OS", mz-sulfoxide)));
        }
    }
}
