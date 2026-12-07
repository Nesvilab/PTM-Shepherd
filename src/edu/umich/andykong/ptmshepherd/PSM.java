package edu.umich.andykong.ptmshepherd;

import edu.umich.andykong.ptmshepherd.core.AAMasses;
import edu.umich.andykong.ptmshepherd.core.Spectrum;

import java.util.*;
import java.util.stream.Collectors;

import static edu.umich.andykong.ptmshepherd.PTMShepherd.reNormName;

/**
 * PSM class to hold parsed line info.
 */
public class PSM {
    public final int lineNum; // 0 indexed starting from header, 1 indexed starting from data
    public ArrayList<String> spLine;
    private final String spec;
    private String fileName;
    private final int specNum;
    private final String peptide;
    private float [] modArr;
    private Float dMass;
    private float calcPepMass;
    private float originalCalcPepMass;
    private final int charge;
    private float originalDeltaMass;	// what was listed in the PSM table before analysis
    private ArrayList<Mod> originalAssignedMods;
    private ArrayList<Mod> assignedMods;		// position -> mass
    private String modifiedPeptide;
    private String originalModifiedPeptide;
    /* Mass of the peptide with its working assigned mods (no delta mass), in double precision from the Calculated
     * Peptide Mass column. calcPepMass is a float, which is only good to ~0.0005 Da at peptide masses. */
    private double baseCalcPepMass;
    /* The working delta mass in double precision, from the Delta Mass column, for writing it back to 4 decimals */
    private double baseDeltaMass;
    /* Whether the working state (delta mass, assigned mods, peptide mass) differs from what the row says: true when
     * MSFragger's mass-diff-to-variable-mod delta was pulled back into the delta mass, or a previous IonQuant prep
     * was undone */
    private boolean workingStateDiffersFromRow;

    public static final double PROTON_MASS = 1.00727646688;
    private static final double HYDROGEN_MASS = 1.00782503;
    private static final double OH_MASS = 17.00273965;

    PSM(int lineNum, String line, int massdiffToVarmod, int specCol, int pepCol, int modPepCol, int chargeCol, int calcMassCol, int dMassCol, int assignedModCol, int msfraggerLocalizationCol) {
        this(lineNum, line, massdiffToVarmod, specCol, pepCol, modPepCol, chargeCol, calcMassCol, dMassCol, assignedModCol, msfraggerLocalizationCol, -1);
    }

    /**
     * @param assignedMassShiftCol the column a previous IonQuant prep wrote this row's mass shift to
     *                             ({@link IonQuantPrep#ASSIGNED_MASS_SHIFT_COL}), or -1. The shift is taken back out of
     *                             the assigned mods and into the delta mass, so the PSM is analyzed as it was before.
     */
    PSM(int lineNum, String line, int massdiffToVarmod, int specCol, int pepCol, int modPepCol, int chargeCol, int calcMassCol, int dMassCol, int assignedModCol, int msfraggerLocalizationCol, int assignedMassShiftCol) {
        this.lineNum = lineNum;
        this.spLine = new ArrayList<>(Arrays.asList(line.replace("\n","").split("\t", -1)));
        this.fileName = null;
        this.spec = reNormName(spLine.get(specCol));
        String[] spSpec = spec.split("\\.", -1);
        specNum = Integer.parseInt(spSpec[spSpec.length-2]);
        this.peptide = spLine.get(pepCol);
        this.charge = Integer.parseInt(spLine.get(chargeCol));
        initializeMods(massdiffToVarmod, dMassCol, assignedModCol, modPepCol, msfraggerLocalizationCol, calcMassCol);
        workingStateDiffersFromRow = !assignedMods.equals(originalAssignedMods) || dMass != originalDeltaMass;
        /* The row's masses in double precision: a float holds 4 decimals only up to ~1000 Da. Mass moved between the
         * mods and the delta mass is rounded to the 4 decimals of the table, so float error does not reach the 4th. */
        double rowCalcMass = Double.parseDouble(spLine.get(calcMassCol));
        double rowDeltaMass = Double.parseDouble(spLine.get(dMassCol));
        double deltaMassMoved = round4((double) dMass - originalDeltaMass);
        if (assignedMassShiftCol >= 0 && assignedMassShiftCol < spLine.size() && !spLine.get(assignedMassShiftCol).trim().isEmpty()) {
            deltaMassMoved = undoAssignedMassShift(spLine.get(assignedMassShiftCol).trim(), rowCalcMass, rowDeltaMass);
        }
        baseCalcPepMass = rowCalcMass + round4(sumMasses(assignedMods) - sumMasses(originalAssignedMods));
        baseDeltaMass = rowDeltaMass + deltaMassMoved;
    }

    public String printLine() {
        return String.join("\t", spLine);
    }

    public void addValAtColumn(int colIdx, String val){
        spLine.add(colIdx, val);
    }

    public void replaceValAtColumn(int colIdx, String val){
        spLine.set(colIdx, val);
    }

    public String getSpec() {
        return spec;
    }

    public int getScanNum() {
        return specNum;
    }

    public String getFileName() {
        if (fileName == null)
            fileName = spec.substring(0, spec.indexOf("."));
        return fileName;
    }

    public String getPeptide() {
        return peptide;
    }

    public int getCharge() {
        return charge;
    }

    public Float getCalcPepmass() {
        return calcPepMass;
    }

    public float getOriginalDeltaMass() {
        return originalDeltaMass;
    }
    public String getModifiedPeptide() {
        return modifiedPeptide;
    }
    public String getOriginalModifiedPeptide() {
        return originalModifiedPeptide;
    }
    public float getCalcPepMass() {
        return calcPepMass;
    }
    public float getOriginalCalcPepMass() {
        return originalCalcPepMass;
    }

    /**
     * Initialize delta mass and assigned mods, accounting for mass-diff-to-varmod setting
     * from MSFragger and any previous modifications to the PSM table (e.g., if this is a re-run)
     * @param massdiffToVarmod MSFragger setting for mass diff to varmod (0 = none, 1 = remove, 2 = keep)
     */
    public void initializeMods(int massdiffToVarmod, int dMassCol, int assignedModCol, int modPepCol, int msfraggerLocalizationCol, int calcMassCol) {
        originalDeltaMass = Float.parseFloat(spLine.get(dMassCol));
        originalAssignedMods = initAssignedMods(assignedModCol);
        originalModifiedPeptide = spLine.get(modPepCol).isEmpty() ? peptide : spLine.get(modPepCol);    // use peptide if no modified peptide
        originalCalcPepMass = Float.parseFloat(spLine.get(calcMassCol));

        if (massdiffToVarmod == 0) {
            // no mass diff to varmod, use original delta mass and assigned mods
            dMass = originalDeltaMass;
            assignedMods = copyMods(originalAssignedMods);
            modifiedPeptide = originalModifiedPeptide;
            calcPepMass = originalCalcPepMass;
        } else {
            String msfraggerLocStr = spLine.get(msfraggerLocalizationCol);
            if (msfraggerLocStr.isEmpty()) {
                // unmodified PSM
                dMass = originalDeltaMass;
                assignedMods = copyMods(originalAssignedMods);
                modifiedPeptide = originalModifiedPeptide;
                calcPepMass = originalCalcPepMass;
            } else {
                // find the variable mod that was the delta mass using the MSFragger localization info
                int deltaMassPos = 0;
                for (int i = 0; i < msfraggerLocStr.length(); i++) {
                    if (Character.isLowerCase(msfraggerLocStr.charAt(i))) {
                        deltaMassPos = i + 1;
                        break;
                    }
                }
                deltaMassPos = handleTerminalDeltaMass(deltaMassPos);

                // remove the delta mass from the assigned mods and add its mass to the dMass for analysis
                assignedMods = new ArrayList<>();
                boolean foundDeltaMod = false;
                float modMassAtDeltaPos = 0.0f;
                for (Mod mod : originalAssignedMods) {
                    if (mod.position != deltaMassPos) {
                        assignedMods.add(mod);
                    } else {
                        // this is the delta mod. Do not include it in the new assigned mods
                        foundDeltaMod = true;
                        modMassAtDeltaPos += mod.mass;  // in case there are multiple (e.g., fixed + offset at same site)
                    }
                }
                // handle C-2 (disulfide) case where the delta mass is actually removal of 2 fixed mods
                boolean overrideForCysDisulfide = false;
                if (deltaMassPos > 0 && deltaMassPos < peptide.length() && peptide.charAt(deltaMassPos - 1) == 'C') {
                    if (checkCysDisulfide(deltaMassPos)) {
                        modMassAtDeltaPos = -2.01565f;  // found disulfide: set mass manually
                        // keep all original assigned mods because we don't know which Cys had the disulfide links if there were >2
                        assignedMods = copyMods(originalAssignedMods);
                        overrideForCysDisulfide = true;
                        if (massdiffToVarmod == 2 ) {
                            dMass = originalDeltaMass + 2 * 57.02146f; // add back two fixed mods if delta mass was kept
                        }
                    }
                }

                // remove the delta mass from the modified peptide if it is present as an assigned mod
                if (foundDeltaMod) {
                    modifiedPeptide = removeModFromModifiedPeptide(originalModifiedPeptide, deltaMassPos);
                } else {
                    modifiedPeptide = originalModifiedPeptide;
                }

                // if delta mass was removed, add it back (but do not if it was kept)
                if (massdiffToVarmod == 1 && foundDeltaMod) {
                    dMass = originalDeltaMass + modMassAtDeltaPos;
                    calcPepMass = originalCalcPepMass - modMassAtDeltaPos;
                } else {
                    // keep same delta mass as original, unless overridden for Cys disulfide case
                    if (!(massdiffToVarmod == 2 && overrideForCysDisulfide)) {
                        dMass = originalDeltaMass;
                    }
                    calcPepMass = originalCalcPepMass;
                }
            }
        }
    }

    private boolean checkCysDisulfide(int deltaMassPos) {
        // check for C-116 mod and two C+57 mods
        boolean hasC116 = false, hasC57 = false;
        int c57count = 0;
        for (Mod mod : originalAssignedMods) {
            if (Math.abs(mod.mass - 57.02146f) < 0.01f) {
                c57count++;
            }
            if (mod.position == deltaMassPos) {
                if (Math.abs(mod.mass + 116.0586f) < 0.01f) {
                    hasC116 = true;
                } else if (Math.abs(mod.mass - 57.02146f) < 0.01f) {
                    hasC57 = true;
                }
            }
        }
        return hasC116 && hasC57 && c57count > 1;
    }

    /**
     * Handle the case where the delta mass is at the N- or C-terminus and has been placed by MSFragger. This means
     * the MSFragger localization string will show it as the first or last side chain, but the assigned modifications
     * string will show it as a terminal modification.
     * Note: if there is both a terminal mod and a side chain mod at the first or last AA, this assumes the terminal
     * mod is the delta mass rather than the side chain mod.
     * todo: (ideally) handle case if there is both an offset & a variable/fixed mod at first or last AA (one terminal and one on side chain). Requires reading pepxml or propagating more info to psm.tsv
     * @param deltaMassPos initial deltaMassPos from MSFragger localization string
     * @return updated deltaMassPos
     */
    private int handleTerminalDeltaMass(int deltaMassPos) {
        if (deltaMassPos == 1) {
            for (Mod mod : originalAssignedMods) {
                if (mod.position == 0) {
                    deltaMassPos = 0;
                    break;
                }
            }
        }
        if (deltaMassPos == peptide.length()) {
            for (Mod mod : originalAssignedMods) {
                if (mod.position == peptide.length() + 1) {
                    deltaMassPos = peptide.length() + 1;
                    break;
                }
            }
        }
        return deltaMassPos;
    }

    public ArrayList<Mod> initAssignedMods(int assignedModCol) {
        ArrayList<Mod> mods = new ArrayList<>();
        String strMods = spLine.get(assignedModCol);
        if (!strMods.isEmpty()) {
            String[] spMods = strMods.split(",", -1);
            for (String spMod : spMods) {
                int p = spMod.indexOf("(");
                int q = spMod.indexOf(")");
                String spos = spMod.substring(0, p).trim();
                float mass = Float.parseFloat(spMod.substring(p + 1, q).trim());
                int pos;
                if (spos.equals("N-term"))
                    pos = 0;
                else if (spos.equals("C-term"))
                    pos = this.getPeptide().length() + 1;   // record C-term as last residue + 1
                else
                    pos = Integer.parseInt(spos.substring(0, spos.length() - 1));
                mods.add(new Mod(pos, mass));
            }
        }
        return mods;
    }

    public float [] getModsAsArray() {
        if (modArr == null) {
            modArr = new float[getPeptide().length()];
            Arrays.fill(modArr, 0.0f);
            for (Mod mod : assignedMods) {
                if (mod.position == 0)
                    modArr[0] = mod.mass;
                else if (mod.position == getPeptide().length() + 1)
                    modArr[modArr.length - 1] = mod.mass; // C-term is last residue + 1, so last index
                else
                    modArr[mod.position-1] = mod.mass;
            }
        }
        return modArr;
    }

    // use this to get the delta mass for actual analyses
    public float getDMass() {
        return dMass;
    }

    public ArrayList<Mod> getAssignedMods() {
        return assignedMods;
    }

    public ArrayList<Mod> getOriginalAssignedMods() {
        return originalAssignedMods;
    }

    private ArrayList<Mod> copyMods(ArrayList<Mod> mods) {
        ArrayList<Mod> newMods = new ArrayList<>();
        for (Mod mod : mods) {
            newMods.add(new Mod(mod.position, mod.mass));
        }
        return newMods;
    }

    public String printAssignedMods() {
        return printAssignedMods(assignedMods);
    }

    public String printAssignedMods(List<Mod> mods) {
        ArrayList<String> modStrs = new ArrayList<>();
        for (Mod mod : mods) {
            modStrs.add(siteLabel(mod.position) + String.format(Locale.ROOT, "(%.4f)", mod.mass));
        }
        return String.join(",", modStrs);
    }

    public String getColumnValue(int colIndex) {
        return spLine.get(colIndex);
    }

    public ArrayList<String> getSpLine() {
        return spLine;
    }

    /**
     * Add a modification to a modified peptide string. If massdiff to varmod was enabled, check if a previous
     * mod needs to be removed first and do so if necessary.
     */
    public void editModifiedPeptide(int modLocation, double modMass, int massdiffToVarmod, int modPeptideCol) {
        if (modLocation == 0 || modLocation == peptide.length() + 1) {
            return;   // do not edit terminal mods because glycan assignment will never adjust them
        }
        if (massdiffToVarmod != 0) {
            int adjustedModIndex = getModPepIndex(modifiedPeptide, modLocation);
            if (modifiedPeptide.charAt(adjustedModIndex + 1) == '[') {
                // previous mod present: remove it
                modifiedPeptide = removeModFromModifiedPeptide(modifiedPeptide, modLocation);
            }
        }
        modifiedPeptide = addModToModifiedPeptide(modifiedPeptide, modLocation, modMass);
        spLine.set(modPeptideCol, modifiedPeptide);
    }

    // add a modification to a modified peptide string
    public static String addModToModifiedPeptide(String previousModPep, int modLocation, double modMass) {
        if (modLocation == 0 || modLocation == previousModPep.length() + 1) {
            return previousModPep;   // do not edit terminal mods because glycan assignment will never adjust them
        }
        int residueIndex = getModPepIndex(previousModPep, modLocation);
        int AAindex = previousModPep.charAt(residueIndex) - 65;		// capital alphabet starts at 65
        int roundedModMass = (int) Math.round(modMass + AAMasses.monoisotopic_masses[AAindex]);     // round to match existing pepxml format
        return previousModPep.substring(0, residueIndex + 1) + String.format("[%d]", roundedModMass) + previousModPep.substring(residueIndex + 1);
    }

    // delete a modification from a modified peptide string
    public String removeModFromModifiedPeptide(String previousModPep, int modLocation) {
        if (modLocation == 0) {
            return previousModPep;   // do not edit terminal mods because glycan assignment will never adjust them
            // N-term mod. Remove n[##] from start (split on first ']')
//            int endBracket = previousModPep.indexOf(']') + 1;
//            return previousModPep.substring(endBracket);
        } else if (modLocation == peptide.length() + 1) {
            return previousModPep;   // do not edit terminal mods because glycan assignment will never adjust them
            // C-term mod. Remove c[##] from end (split on last '[')
//            int startBracket = previousModPep.lastIndexOf('[');
//            return previousModPep.substring(0, startBracket - 1);   // need to also remove preceding 'c'
        } else {
            // non-terminal mods
            int adjustedIndex = getModPepIndex(previousModPep, modLocation);

            // Find the start and end of the bracketed number
            int startBracket = previousModPep.indexOf('[', adjustedIndex);
            int endBracket = previousModPep.indexOf(']', startBracket) + 1;

            // Remove the bracketed number
            return previousModPep.substring(0, startBracket) + previousModPep.substring(endBracket);
        }
    }

    // get the 0-indexed site in a modified peptide String for the mod location (including other mods, if present)
    // Note: does NOT handle terminal mods (since glycan assignment will never adjust them)
    private static int getModPepIndex(String previousModPep, int modLocation) {
        int residueIndex = -1;
        int letterCount = 0;
        for (int i = 0; i <= previousModPep.length(); i++) {
            if (letterCount == modLocation) {
                residueIndex = i;
                break;
            }
            if (Character.isUpperCase(previousModPep.charAt(i))) {
                letterCount++;
            }
        }
        return residueIndex - 1;
    }

    /** Mass of the peptide with its working assigned mods and without the delta mass, from the table in double precision */
    public double getBaseCalcPepMass() {
        return baseCalcPepMass;
    }

    /**
     * Take a mass shift a previous IonQuant prep wrote to this row back out of the assigned mods, peptide mass and
     * modified peptide, and into the delta mass, so the PSM is analyzed exactly as before the prep.
     * @param massShiftStr the row's {@link IonQuantPrep#ASSIGNED_MASS_SHIFT_COL} cell, e.g. "5S(79.9663)" or "N-term(14.0157)"
     * @param rowCalcMass  the row's Calculated Peptide Mass
     * @param rowDeltaMass the row's Delta Mass
     * @return the mass shift, moved into the delta mass
     */
    private double undoAssignedMassShift(String massShiftStr, double rowCalcMass, double rowDeltaMass) {
        Mod shift = parseModString(massShiftStr);
        double shiftMass = Double.parseDouble(massShiftStr.substring(massShiftStr.indexOf('(') + 1, massShiftStr.lastIndexOf(')')).trim());
        /* Masses are restored through their 4-decimal strings, so they are bit for bit the floats the unprepared table
         * is read as: Philosopher's 4-decimal delta masses sit exactly on histogram bin edges, so a float one ulp off
         * can move a PSM to the next bin and the peak apex with it. */
        dMass = roundTo4Decimals(rowDeltaMass + shiftMass);
        calcPepMass = roundTo4Decimals(rowCalcMass - shiftMass);
        /* The site holds the shift alone, which is removed, or nothing, if the shift cancelled a mod out, which is put
         * back where Philosopher lists it. A table prepared before shifts were kept off sites with a mod can instead
         * hold the shift plus the mod the site had: the shift is taken back off, leaving that mod. */
        int index = indexOfSite(assignedMods, shift.position);
        double siteMass = index == -1 ? 0 : round4(assignedMods.get(index).mass);
        float remainingSiteMass = roundTo4Decimals(siteMass - shiftMass);
        if (Math.abs(remainingSiteMass) < 0.0005) {
            remainingSiteMass = 0;
            if (index != -1)
                assignedMods.remove(index);
        } else if (index != -1) {
            assignedMods.set(index, new Mod(shift.position, remainingSiteMass));
        } else {
            assignedMods.add(philosopherIndex(assignedMods, shift.position), new Mod(shift.position, remainingSiteMass));
        }
        modifiedPeptide = setModifiedPeptideSite(modifiedPeptide, peptide, shift.position, remainingSiteMass);
        modArr = null;
        workingStateDiffersFromRow = true;
        return shiftMass;
    }

    private static int indexOfSite(List<Mod> mods, int position) {
        for (int i = 0; i < mods.size(); i++) {
            if (mods.get(i).position == position)
                return i;
        }
        return -1;
    }

    /**
     * Where a mod at a site goes in a list of mods in the order Philosopher writes Assigned Modifications: N-term
     * first, then residues by their label as text ("12C" before "4C"), then C-term
     */
    private int philosopherIndex(List<Mod> mods, int position) {
        int i = 0;
        while (i < mods.size() && comparePhilosopherOrder(mods.get(i).position, position) < 0) {
            i++;
        }
        return i;
    }

    private int comparePhilosopherOrder(int positionA, int positionB) {
        int groupA = positionA == 0 ? 0 : positionA == peptide.length() + 1 ? 2 : 1;
        int groupB = positionB == 0 ? 0 : positionB == peptide.length() + 1 ? 2 : 1;
        if (groupA != groupB)
            return Integer.compare(groupA, groupB);
        return siteLabel(positionA).compareTo(siteLabel(positionB));
    }

    /** A mass to the 4 decimals of the table: recovers the value a float was read from, for masses up to ~1000 Da */
    static double round4(double mass) {
        return Math.round(mass * 10000) / 10000.0;
    }

    /** Parse one Philosopher-format mod: "5S(79.9663)", "N-term(42.0106)" or "C-term(-0.9840)" */
    private Mod parseModString(String modStr) {
        int p = modStr.indexOf('(');
        int q = modStr.lastIndexOf(')');
        String spos = modStr.substring(0, p).trim();
        float mass = Float.parseFloat(modStr.substring(p + 1, q).trim());
        int pos;
        if (spos.equals("N-term"))
            pos = 0;
        else if (spos.equals("C-term"))
            pos = peptide.length() + 1;
        else
            pos = Integer.parseInt(spos.substring(0, spos.length() - 1));
        return new Mod(pos, mass);
    }

    /** The float a table cell holding this value to 4 decimals is read as */
    static float roundTo4Decimals(double value) {
        return Float.parseFloat(String.format(Locale.ROOT, "%.4f", value));
    }

    private static double sumMasses(List<Mod> mods) {
        double sum = 0;
        for (Mod mod : mods) {
            sum += mod.mass;
        }
        return sum;
    }

    /** Philosopher-format site label for a mod position: "N-term", "C-term", or e.g. "5S" */
    public String siteLabel(int position) {
        if (position == 0)
            return "N-term";
        else if (position == peptide.length() + 1)
            return "C-term";
        else
            return position + String.valueOf(peptide.charAt(position - 1));
    }

    /**
     * Write this PSM's row for quantification: its working state (delta mass, assigned mods, peptide mass), plus a mass
     * shift written as a modification at a site that has none, or as the removal of the mod at its site. The PSM's
     * working state itself is left as is, so it still describes the PSM as analyzed, and reading the row back (with its
     * assigned mass shift) gives the same state again.
     * @param position site of the mass shift: 0 = N-term, 1 to peptide length = residue, peptide length + 1 = C-term.
     *                 Ignored without a shift. If it has a working mod, the shift must be that mod's mass taken off,
     *                 which removes it: a shift is never summed with a mod (Assigned Modifications holds one mass per
     *                 site), as e.g. a TMT label's N-term(229.1629) would become N-term(245.1578), which downstream tools
     *                 cannot read as a label plus a shift.
     * @param shift    mass shift moved from the delta mass into the peptide mass, or null to write only the working
     *                 state, which is skipped when the row already holds it
     * @throws IllegalArgumentException if the site has a working mod the shift does not cancel out
     */
    public void writeForQuant(int position, Float shift, int dMassCol, int calcMassCol, int calcMzCol, int assignedModCol, int modPepCol) {
        if (shift == null) {
            if (workingStateDiffersFromRow) {
                writeRow(assignedMods, modifiedPeptide, baseCalcPepMass, baseDeltaMass, dMassCol, calcMassCol, calcMzCol, assignedModCol, modPepCol);
            }
            return;
        }

        ArrayList<Mod> newMods = copyMods(assignedMods);
        int index = indexOfSite(newMods, position);
        float siteMass;
        if (index == -1) {
            siteMass = shift;
            if (Math.abs(shift) >= 0.0005)
                newMods.add(philosopherIndex(newMods, position), new Mod(position, shift));
        } else if (Math.abs(round4(newMods.get(index).mass) + round4(shift)) < 0.0005) {
            siteMass = 0;
            newMods.remove(index);
        } else {
            throw new IllegalArgumentException(String.format("Cannot write mass shift %.4f at %s of %s, which has a mod it does not cancel out: %s",
                    shift, siteLabel(position), peptide, printAssignedMods()));
        }
        String newModPep = setModifiedPeptideSite(modifiedPeptide, peptide, position, siteMass);
        double shiftMass = round4(shift);
        writeRow(newMods, newModPep, baseCalcPepMass + shiftMass, baseDeltaMass - shiftMass, dMassCol, calcMassCol, calcMzCol, assignedModCol, modPepCol);
    }

    private void writeRow(List<Mod> mods, String modPep, double calcMass, double deltaMass, int dMassCol, int calcMassCol, int calcMzCol, int assignedModCol, int modPepCol) {
        spLine.set(assignedModCol, printAssignedMods(mods));
        // Philosopher leaves Modified Peptide blank for a peptide without variable mods
        spLine.set(modPepCol, modPep.contains("[") ? modPep : "");
        spLine.set(calcMassCol, String.format(Locale.ROOT, "%.4f", calcMass));
        spLine.set(calcMzCol, String.format(Locale.ROOT, "%.4f", (calcMass + charge * PROTON_MASS) / charge));
        spLine.set(dMassCol, String.format(Locale.ROOT, "%.4f", deltaMass));
    }

    /**
     * Set the mod mass at one site of a Philosopher-format modified peptide string (e.g. n[43]PEPM[147]TIDE), where
     * each bracket holds the residue (or terminal group) mass plus its mods, rounded to an integer.
     * @param modPep    modified peptide, or the bare/blank peptide if it has no mods
     * @param peptide   unmodified peptide sequence
     * @param position  0 = N-term, peptide length + 1 = C-term, otherwise residue position (1-indexed)
     * @param totalMass total mod mass at the site; 0 removes the site's bracket
     */
    public static String setModifiedPeptideSite(String modPep, String peptide, int position, double totalMass) {
        if (modPep == null || modPep.isEmpty())
            modPep = peptide;
        boolean hasMod = Math.abs(totalMass) >= 0.0005;
        if (position == 0) {
            if (modPep.startsWith("n["))
                modPep = modPep.substring(modPep.indexOf(']') + 1);
            return hasMod ? String.format("n[%d]", Math.round(HYDROGEN_MASS + totalMass)) + modPep : modPep;
        }
        if (position == peptide.length() + 1) {
            int cStart = modPep.lastIndexOf("c[");
            if (cStart >= 0 && modPep.endsWith("]"))
                modPep = modPep.substring(0, cStart);
            return hasMod ? modPep + String.format("c[%d]", Math.round(OH_MASS + totalMass)) : modPep;
        }

        // find the residue: the position-th upper case letter
        int residueIndex = -1;
        int letterCount = 0;
        for (int i = 0; i < modPep.length(); i++) {
            if (Character.isUpperCase(modPep.charAt(i)) && ++letterCount == position) {
                residueIndex = i;
                break;
            }
        }
        if (residueIndex < 0)
            throw new IllegalArgumentException(String.format("No residue %d in modified peptide %s", position, modPep));
        String before = modPep.substring(0, residueIndex + 1);
        String after = modPep.substring(residueIndex + 1);
        if (after.startsWith("["))
            after = after.substring(after.indexOf(']') + 1);
        if (!hasMod)
            return before + after;
        double residueMass = AAMasses.monoisotopic_masses[modPep.charAt(residueIndex) - 'A'];
        return before + String.format("[%d]", Math.round(residueMass + totalMass)) + after;
    }

    public String toString() {
        return String.join("\t", this.spLine);
    }

}