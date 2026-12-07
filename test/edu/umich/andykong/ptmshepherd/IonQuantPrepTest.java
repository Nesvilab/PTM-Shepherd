package edu.umich.andykong.ptmshepherd;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import java.io.File;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.TreeSet;

import static org.junit.jupiter.api.Assertions.*;

public class IonQuantPrepTest {

    private static final double TOL = 0.00011;
    private static final String HEADER = String.join("\t", "Spectrum", "Peptide", "Modified Peptide", "Charge",
            "Calibrated Observed Mass", "Calculated Peptide Mass", "Calculated M/Z", "Delta Mass",
            "Assigned Modifications", "Observed Modifications", "MSFragger Localization", "Mapped Proteins");

    /* zero, first isotope error, phospho, methyl, oxidation */
    private static final double[][] PEAKS = {
            {0.0000, 1.0034, 79.9663, 14.0157, 15.9949},
            {-0.0100, 0.9934, 79.9563, 14.0057, 15.9849},
            {0.0100, 1.0134, 79.9763, 14.0257, 16.0049}};

    @TempDir
    Path tempDir;

    /** A psm.tsv row whose observed mass is its peptide mass plus delta mass, plus {@code massError} */
    private static String row(int scan, String peptide, String modPep, int charge, double calcMass, double delta,
                              String assignedMods, String localization, double massError) {
        return String.join("\t", String.format("run.%05d.%05d.%d", scan, scan, charge), peptide, modPep,
                String.valueOf(charge), String.format("%.4f", calcMass + delta + massError), String.format("%.4f", calcMass),
                String.format("%.4f", (calcMass + charge * PSM.PROTON_MASS) / charge), String.format("%.4f", delta),
                assignedMods, "", localization, "");
    }

    private static String row(int scan, String peptide, String modPep, int charge, double calcMass, double delta,
                              String assignedMods, String localization) {
        return row(scan, peptide, modPep, charge, calcMass, delta, assignedMods, localization, 0);
    }

    private File writeTable(String name, String... rows) throws IOException {
        File f = tempDir.resolve(name).toFile();
        List<String> lines = new ArrayList<>();
        lines.add(HEADER);
        lines.addAll(Arrays.asList(rows));
        Files.write(f.toPath(), lines, StandardCharsets.UTF_8);
        return f;
    }

    private static String cell(PSMFile table, int row, String column) {
        return table.psms.get(row).getColumnValue(table.getColumn(column));
    }

    private File openSearchTable() throws IOException {
        return writeTable("psm.tsv",
                row(1, "PEPTIDEK", "", 2, 927.4549, 0.0012, "", ""),                                    // zero peak
                row(2, "PEPTSIDEK", "", 2, 1014.4869, 79.9671, "", "PEPtsIDEK"),                        // phospho, T4 or S5
                row(3, "PEPTSIDEK", "", 2, 1014.4869, 79.9655, "", "PEPTsIDEK"),                        // phospho, S5
                row(4, "PEPTSIDEK", "", 2, 1014.4869, 1.0040, "", "PEPTSIDEK"),                         // isotope error
                row(5, "AMDCK", "AM[147]DCK", 2, 640.2302, 14.0160, "2M(15.9949),4C(57.0215)", "AmDCK"), // methyl on oxidized M
                row(6, "ACDEFK", "n[43]ACDEFK", 2, 753.3100, 15.9945, "N-term(42.0106)", ""),           // oxidation, not localized
                row(7, "GGGGK", "", 2, 374.1907, 123.4567, "", "gGGGK"),                                 // in no peak
                row(8, "PEPTSIDEK", "", 2, 1014.4869, 79.9660, "", "PEPTsIDEK", 2.0));                  // observed mass off
    }

    @Test
    public void writesMassShiftsAsModifications() throws IOException {
        File psmFile = openSearchTable();
        PSMFile table = new PSMFile(psmFile, 0);
        File massList = tempDir.resolve("masses.txt").toFile();

        IonQuantPrep.Summary summary = new IonQuantPrep(PEAKS, 0.01, 0).prepare(List.of(table), massList);
        assertEquals(4, summary.inPeak);
        assertEquals(1, summary.outsidePeaks);
        assertEquals(2, summary.unmodified);
        assertEquals(1, summary.inconsistent);

        PSMFile prepped = new PSMFile(psmFile, 0);
        assertEquals(HEADER.split("\t").length + 1, prepped.headers.length);
        assertEquals(prepped.assignedModCol + 1, prepped.assignedMassShiftCol);

        // unmodified rows are left as they were
        assertEquals("", cell(prepped, 0, "Assigned Modifications"));
        assertEquals("0.0012", cell(prepped, 0, "Delta Mass"));
        assertEquals("", cell(prepped, 0, IonQuantPrep.ASSIGNED_MASS_SHIFT_COL));
        assertEquals("1.0040", cell(prepped, 3, "Delta Mass"));
        assertEquals("", cell(prepped, 3, "Assigned Modifications"));

        // both phospho PSMs get the peak apex, each at the site its own localization gives (the first of tied sites)
        assertEquals("4T(79.9663)", cell(prepped, 1, "Assigned Modifications"));
        assertEquals("4T(79.9663)", cell(prepped, 1, IonQuantPrep.ASSIGNED_MASS_SHIFT_COL));
        assertEquals("PEPT[181]SIDEK", cell(prepped, 1, "Modified Peptide"));
        assertEquals("5S(79.9663)", cell(prepped, 2, "Assigned Modifications"));
        assertEquals("5S(79.9663)", cell(prepped, 2, IonQuantPrep.ASSIGNED_MASS_SHIFT_COL));
        assertEquals("PEPTS[167]IDEK", cell(prepped, 2, "Modified Peptide"));
        for (int i : new int[]{1, 2}) {
            assertEquals(1014.4869 + 79.9663, Double.parseDouble(cell(prepped, i, "Calculated Peptide Mass")), TOL);
            assertEquals((1014.4869 + 79.9663 + 2 * PSM.PROTON_MASS) / 2, Double.parseDouble(cell(prepped, i, "Calculated M/Z")), TOL);
        }
        assertEquals(0.0008, Double.parseDouble(cell(prepped, 1, "Delta Mass")), TOL);
        assertEquals(-0.0008, Double.parseDouble(cell(prepped, 2, "Delta Mass")), TOL);

        // a shift on a site that has a mod already is summed with it: one mass per site
        assertEquals("2M(30.0106),4C(57.0215)", cell(prepped, 4, "Assigned Modifications"));
        assertEquals("2M(14.0157)", cell(prepped, 4, IonQuantPrep.ASSIGNED_MASS_SHIFT_COL));
        assertEquals("AM[161]DCK", cell(prepped, 4, "Modified Peptide"));

        // without localization, the N-terminus
        assertEquals("N-term(58.0055)", cell(prepped, 5, "Assigned Modifications"));
        assertEquals("n[59]ACDEFK", cell(prepped, 5, "Modified Peptide"));
        assertEquals(753.3100 + 15.9949, Double.parseDouble(cell(prepped, 5, "Calculated Peptide Mass")), TOL);

        // outside all peaks: its own delta mass
        assertEquals("1G(123.4567)", cell(prepped, 6, "Assigned Modifications"));
        assertEquals(0.0, Double.parseDouble(cell(prepped, 6, "Delta Mass")), TOL);

        // a row whose masses do not add up is not touched
        assertEquals("", cell(prepped, 7, "Assigned Modifications"));
        assertEquals("79.9660", cell(prepped, 7, "Delta Mass"));

        // every mass written to Assigned Modifications that IonQuant was not already given
        assertEquals(List.of("30.0106", "58.0055", "79.9663", "123.4567"), Files.readAllLines(massList.toPath()));
    }

    @Test
    public void preparedTableIsReadAsBefore() throws IOException {
        File psmFile = openSearchTable();
        PSMFile original = new PSMFile(psmFile, 0);
        new IonQuantPrep(PEAKS, 0.01, 0).prepare(List.of(original), tempDir.resolve("masses.txt").toFile());

        PSMFile prepped = new PSMFile(psmFile, 0);
        PSMFile unprepped = new PSMFile(openSearchTable(), 0);
        for (int i = 0; i < unprepped.psms.size(); i++) {
            PSM before = unprepped.psms.get(i);
            PSM after = prepped.psms.get(i);
            assertEquals(before.getDMass(), after.getDMass(), TOL, "delta mass of row " + i);
            assertEquals(before.getBaseCalcPepMass(), after.getBaseCalcPepMass(), TOL, "peptide mass of row " + i);
            assertEquals(before.printAssignedMods(), after.printAssignedMods(), "mods of row " + i);
        }
    }

    @Test
    public void preparingAgainGivesTheSameTable() throws IOException {
        File psmFile = openSearchTable();
        new IonQuantPrep(PEAKS, 0.01, 0).prepare(List.of(new PSMFile(psmFile, 0)), tempDir.resolve("masses.txt").toFile());
        List<String> once = Files.readAllLines(psmFile.toPath());
        new IonQuantPrep(PEAKS, 0.01, 0).prepare(List.of(new PSMFile(psmFile, 0)), tempDir.resolve("masses.txt").toFile());
        assertEquals(once, Files.readAllLines(psmFile.toPath()));
    }

    @Test
    public void preparingWithFewerPeaksTakesShiftsBackOut() throws IOException {
        File psmFile = openSearchTable();
        new IonQuantPrep(PEAKS, 0.01, 0).prepare(List.of(new PSMFile(psmFile, 0)), tempDir.resolve("masses.txt").toFile());
        // without the phospho peak, each phospho PSM keeps its own delta mass, at its own site (T4, the first of row 2's tie)
        double[][] fewerPeaks = {{0.0, 15.9949}, {-0.01, 15.9849}, {0.01, 16.0049}};
        IonQuantPrep.Summary summary = new IonQuantPrep(fewerPeaks, 0.01, 0).prepare(List.of(new PSMFile(psmFile, 0)),
                tempDir.resolve("masses.txt").toFile());
        PSMFile prepped = new PSMFile(psmFile, 0);
        assertEquals("5S(79.9655)", cell(prepped, 2, "Assigned Modifications"));
        assertEquals(0.0, Double.parseDouble(cell(prepped, 2, "Delta Mass")), TOL);
        // 79.9671 is too close to 79.9655 for IonQuant to tell apart: written as 79.9655, the delta mass keeps the rest
        assertEquals(1, summary.snapped);
        assertEquals("4T(79.9655)", cell(prepped, 1, "Assigned Modifications"));
        assertEquals("4T(79.9655)", cell(prepped, 1, IonQuantPrep.ASSIGNED_MASS_SHIFT_COL));
        assertEquals("PEPT[181]SIDEK", cell(prepped, 1, "Modified Peptide"));
        assertEquals(0.0016, Double.parseDouble(cell(prepped, 1, "Delta Mass")), TOL);
        assertEquals(79.9671, prepped.psms.get(1).getDMass(), TOL);
        // the methyl peak is gone too: its own mass, still summed with the oxidation at M2
        assertEquals("2M(30.0109),4C(57.0215)", cell(prepped, 4, "Assigned Modifications"));
        assertEquals("2M(14.0160)", cell(prepped, 4, IonQuantPrep.ASSIGNED_MASS_SHIFT_COL));
        assertEquals(List.of("30.0109", "58.0055", "79.9655", "123.4567"),
                Files.readAllLines(tempDir.resolve("masses.txt")));
    }

    @Test
    public void shiftCancellingAModRemovesItAndReadingBackRestoresIt() throws IOException {
        // a loss of the oxidation already on M2
        File psmFile = writeTable("psm.tsv",
                row(1, "AMDCK", "AM[147]DCK", 2, 640.2302, -15.9945, "2M(15.9949),4C(57.0215)", "AmDCK"));
        double[][] peaks = {{-15.9949, 0.0}, {-16.0049, -0.01}, {-15.9849, 0.01}};
        new IonQuantPrep(peaks, 0.01, 0).prepare(List.of(new PSMFile(psmFile, 0)), tempDir.resolve("masses.txt").toFile());

        PSMFile prepped = new PSMFile(psmFile, 0);
        assertEquals("4C(57.0215)", cell(prepped, 0, "Assigned Modifications"));
        assertEquals("", cell(prepped, 0, "Modified Peptide"));
        assertEquals("2M(-15.9949)", cell(prepped, 0, IonQuantPrep.ASSIGNED_MASS_SHIFT_COL));
        assertEquals(0.0004, Double.parseDouble(cell(prepped, 0, "Delta Mass")), TOL);
        assertEquals(640.2302 - 15.9949, Double.parseDouble(cell(prepped, 0, "Calculated Peptide Mass")), TOL);
        assertEquals(List.of(), Files.readAllLines(tempDir.resolve("masses.txt")));

        PSM read = prepped.psms.get(0);
        assertEquals("2M(15.9949),4C(57.0215)", read.printAssignedMods());
        assertEquals(-15.9945, read.getDMass(), TOL);
        assertEquals(640.2302, read.getBaseCalcPepMass(), TOL);

        List<String> once = Files.readAllLines(psmFile.toPath());
        new IonQuantPrep(peaks, 0.01, 0).prepare(List.of(prepped), tempDir.resolve("masses.txt").toFile());
        assertEquals(once, Files.readAllLines(psmFile.toPath()));
    }

    @Test
    public void modOrderAndMassesSurviveTheRoundTrip() throws IOException {
        // Philosopher lists mods by site label as text, not position; masses past ~1000 Da are beyond a float's 4 decimals
        File psmFile = writeTable("psm.tsv",
                row(1, "ACDCAAAAAAACACK", "", 2, 3456.7891, 14.0160, "12C(57.0215),14C(57.0215),2C(57.0215),4C(57.0215)", "ACDcAAAAAAACACK"),
                row(2, "GGGGK", "", 1, 374.1907, 397.2798, "", "gGGGK"));
        PSMFile original = new PSMFile(psmFile, 0);
        new IonQuantPrep(PEAKS, 0.01, 0).prepare(List.of(original), tempDir.resolve("masses.txt").toFile());

        PSMFile prepped = new PSMFile(psmFile, 0);
        assertEquals("12C(57.0215),14C(57.0215),2C(57.0215),4C(71.0372)", cell(prepped, 0, "Assigned Modifications"));
        assertEquals("3470.8048", cell(prepped, 0, "Calculated Peptide Mass"));
        assertEquals("1736.4097", cell(prepped, 0, "Calculated M/Z"));
        assertEquals("0.0003", cell(prepped, 0, "Delta Mass"));
        assertEquals("1G(397.2798)", cell(prepped, 1, "Assigned Modifications"));
        assertEquals("772.4778", cell(prepped, 1, "Calculated M/Z"));
        assertEquals("0.0000", cell(prepped, 1, "Delta Mass"));

        PSMFile unprepped = new PSMFile(writeTable("unprepped.tsv",
                row(1, "ACDCAAAAAAACACK", "", 2, 3456.7891, 14.0160, "12C(57.0215),14C(57.0215),2C(57.0215),4C(57.0215)", "ACDcAAAAAAACACK"),
                row(2, "GGGGK", "", 1, 374.1907, 397.2798, "", "gGGGK")), 0);
        for (int i = 0; i < 2; i++) {
            PSM before = unprepped.psms.get(i);
            PSM after = prepped.psms.get(i);
            assertEquals(before.printAssignedMods(), after.printAssignedMods());
            assertEquals(before.getDMass(), after.getDMass(), 0.0, "delta mass, bit for bit");
            assertEquals(before.getCalcPepMass(), after.getCalcPepMass(), 0.0, "peptide mass, bit for bit");
            assertEquals(before.getBaseCalcPepMass(), after.getBaseCalcPepMass(), 1e-9);
        }

        List<String> once = Files.readAllLines(psmFile.toPath());
        new IonQuantPrep(PEAKS, 0.01, 0).prepare(List.of(prepped), tempDir.resolve("masses.txt").toFile());
        assertEquals(once, Files.readAllLines(psmFile.toPath()));
    }

    @Test
    public void cancelledModGoesBackWherePhilosopherListsIt() throws IOException {
        File psmFile = writeTable("psm.tsv",
                row(1, "AMDCK", "n[43]AM[147]DCK", 2, 682.2408, -15.9945, "N-term(42.0106),2M(15.9949),4C(57.0215)", "AmDCK"));
        double[][] peaks = {{-15.9949, 0.0}, {-16.0049, -0.01}, {-15.9849, 0.01}};
        new IonQuantPrep(peaks, 0.01, 0).prepare(List.of(new PSMFile(psmFile, 0)), tempDir.resolve("masses.txt").toFile());
        PSMFile prepped = new PSMFile(psmFile, 0);
        assertEquals("N-term(42.0106),4C(57.0215)", cell(prepped, 0, "Assigned Modifications"));
        assertEquals("n[43]AMDCK", cell(prepped, 0, "Modified Peptide"));
        assertEquals("N-term(42.0106),2M(15.9949),4C(57.0215)", prepped.psms.get(0).printAssignedMods());
    }

    @Test
    public void massesWrittenAreSpacedForIonQuant() {
        Map<Double, Integer> psmsBySiteMass = new HashMap<>();
        psmsBySiteMass.put(79.9663, 5);
        psmsBySiteMass.put(79.9655, 1);
        psmsBySiteMass.put(79.9671, 1);
        psmsBySiteMass.put(15.9960, 3);
        psmsBySiteMass.put(100.0000, 2);
        psmsBySiteMass.put(100.0020, 2);
        psmsBySiteMass.put(0.0015, 1);
        Map<Double, Double> spaced = IonQuantPrep.spaceMasses(psmsBySiteMass, new TreeSet<>(List.of(15.9949)));
        assertEquals(79.9663, spaced.get(79.9663));  // the most PSMs: kept
        assertEquals(79.9663, spaced.get(79.9655));  // too close to it, on either side
        assertEquals(79.9663, spaced.get(79.9671));
        assertEquals(15.9949, spaced.get(15.9960));  // too close to a mass the tables have
        assertEquals(100.0000, spaced.get(100.0000));
        assertEquals(100.0020, spaced.get(100.0020)); // just far enough
        assertEquals(0.0, spaced.get(0.0015));       // no mod at all
    }

    @Test
    public void massDiffToVariableModTableIsDiscretized() throws IOException {
        // mass_diff_to_variable_mod 1: MSFragger moved the continuous delta mass into a mod at its best site
        File psmFile = writeTable("psm.tsv",
                row(1, "PEPTSIDEK", "PEPTS[167]IDEK", 2, 1014.4869 + 79.9671, 0.0, "5S(79.9671)", "PEPTsIDEK"),
                row(2, "PEPTSIDEK", "PEPT[181]SIDEK", 2, 1014.4869 + 79.9655, 0.0, "4T(79.9655)", "PEPtSIDEK"),
                row(3, "PEPTSIDEK", "PEPTS[167]IDEK", 2, 1014.4869 + 79.9660, 0.0, "5S(79.9660)", "PEPTsIDEK"));
        IonQuantPrep.Summary summary = new IonQuantPrep(PEAKS, 0.01, 0).prepare(List.of(new PSMFile(psmFile, 1)),
                tempDir.resolve("masses.txt").toFile());
        assertEquals(3, summary.inPeak);

        PSMFile prepped = new PSMFile(psmFile, 1);  // read as mode 0 now, as the prep rewrote it
        assertEquals(0, prepped.massdiffToVarmod);
        // one mass, each at the PSM's own site
        for (int i : new int[]{0, 2}) {
            assertEquals("5S(79.9663)", cell(prepped, i, "Assigned Modifications"));
            assertEquals("PEPTS[167]IDEK", cell(prepped, i, "Modified Peptide"));
        }
        assertEquals("4T(79.9663)", cell(prepped, 1, "Assigned Modifications"));
        assertEquals("PEPT[181]SIDEK", cell(prepped, 1, "Modified Peptide"));
        for (int i = 0; i < 3; i++) {
            assertEquals(1014.4869 + 79.9663, Double.parseDouble(cell(prepped, i, "Calculated Peptide Mass")), TOL);
        }
        assertEquals(0.0008, Double.parseDouble(cell(prepped, 0, "Delta Mass")), TOL);
        assertEquals(-0.0008, Double.parseDouble(cell(prepped, 1, "Delta Mass")), TOL);
        assertEquals(79.9671, prepped.psms.get(0).getDMass(), TOL);
    }

    @Test
    public void massShiftSkipsZeroAndIsotopeErrors() {
        assertNull(IonQuantPrep.massShift(0.0012, 0.0, 0.01));
        assertNull(IonQuantPrep.massShift(2.0080, null, 0.01));           // second isotope, in no peak
        assertNull(IonQuantPrep.massShift(-1.0030, -1.0034, 0.01));
        assertEquals(Float.valueOf(0.9840f), IonQuantPrep.massShift(0.9852, 0.9840, 0.01)); // deamidation is not an isotope error
        assertEquals(Float.valueOf(79.9663f), IonQuantPrep.massShift(79.9671, 79.96634, 0.01));
        assertEquals(Float.valueOf(0.0150f), IonQuantPrep.massShift(0.0150, null, 0.01));
    }

    @Test
    public void siteIsThePsmsOwnLocalizationOrNTerm() {
        assertEquals(4, IonQuantPrep.localizedSite("PEPtI", "PEPTI"));
        assertEquals(1, IonQuantPrep.localizedSite("pePti", "PEPTI"));   // a tie goes to the first
        assertEquals(0, IonQuantPrep.localizedSite("PEPTI", "PEPTI"));   // not localized
        assertEquals(0, IonQuantPrep.localizedSite("", "PEPTI"));
        assertEquals(0, IonQuantPrep.localizedSite("PEPtIK", "PEPTI"));  // not this peptide's
    }

    @Test
    public void psmsOfOnePeptideAndShiftKeepTheirOwnSites() throws IOException {
        // three PSMs of one precursor, localized to different sites: none is moved to another PSM's site
        File psmFile = writeTable("psm.tsv",
                row(1, "PEPTSIDEK", "", 2, 1014.4869, 79.9663, "", "PEPTsIDEK"),
                row(2, "PEPTSIDEK", "", 2, 1014.4869, 79.9663, "", "PEPTsIDEK"),
                row(3, "PEPTSIDEK", "", 2, 1014.4869, 79.9663, "", "PEPtSIDEK"));
        new IonQuantPrep(PEAKS, 0.01, 0).prepare(List.of(new PSMFile(psmFile, 0)), tempDir.resolve("masses.txt").toFile());
        PSMFile prepped = new PSMFile(psmFile, 0);
        assertEquals("5S(79.9663)", cell(prepped, 0, "Assigned Modifications"));
        assertEquals("5S(79.9663)", cell(prepped, 1, "Assigned Modifications"));
        assertEquals("4T(79.9663)", cell(prepped, 2, "Assigned Modifications"));
        assertEquals("PEPT[181]SIDEK", cell(prepped, 2, "Modified Peptide"));
    }

    /** TMT: a shift on the N-terminus or a K, which carry the label, goes to the C-terminus; one on another residue stays */
    @Test
    public void shiftsOnLabelSitesGoToTheCTerminus() throws IOException {
        File psmFile = writeTable("psm.tsv",
                row(1, "PEPTIDEK", "n[230]PEPTIDEK[357]", 2, 1385.7808, 15.9945, "N-term(229.1629),8K(229.1629)", ""),           // not localized
                row(2, "PEPTIDEK", "n[230]PEPTIDEK[357]", 2, 1385.7808, 14.0160, "N-term(229.1629),8K(229.1629)", "PEPTIDEk"),   // the K
                row(3, "PEPTSIDEK", "n[230]PEPTSIDEK[357]", 2, 1472.8128, 79.9660, "N-term(229.1629),9K(229.1629)", "PEPTsIDEK")); // S5
        IonQuantPrep.Summary summary = new IonQuantPrep(PEAKS, 0.01, 0, "nK").prepare(List.of(new PSMFile(psmFile, 0)),
                tempDir.resolve("masses.txt").toFile());
        assertEquals(3, summary.inPeak);
        assertEquals(2, summary.movedToCTerm);
        assertEquals(0, summary.leftOnLabelSite);

        PSMFile prepped = new PSMFile(psmFile, 0);
        assertEquals("N-term(229.1629),8K(229.1629),C-term(15.9949)", cell(prepped, 0, "Assigned Modifications"));
        assertEquals("C-term(15.9949)", cell(prepped, 0, IonQuantPrep.ASSIGNED_MASS_SHIFT_COL));
        assertEquals("n[230]PEPTIDEK[357]c[33]", cell(prepped, 0, "Modified Peptide"));
        assertEquals(1385.7808 + 15.9949, Double.parseDouble(cell(prepped, 0, "Calculated Peptide Mass")), TOL);
        assertEquals("N-term(229.1629),8K(229.1629),C-term(14.0157)", cell(prepped, 1, "Assigned Modifications"));
        assertEquals("N-term(229.1629),5S(79.9663),9K(229.1629)", cell(prepped, 2, "Assigned Modifications"));
        // read back, the shift written at the C-terminus is the delta mass again
        assertEquals(15.9945, prepped.psms.get(0).getDMass(), TOL);
        assertEquals(14.0160, prepped.psms.get(1).getDMass(), TOL);
    }

    /** A shift moved off a label site to a C-terminus that is a label site too, or has a mod, is not written */
    @Test
    public void aShiftWithNoSiteToGoToIsLeftOut() throws IOException {
        File psmFile = writeTable("psm.tsv",
                row(1, "PEPTIDEK", "n[230]PEPTIDEK[357]", 2, 1385.7808, 15.9945, "N-term(229.1629),8K(229.1629)", ""),
                row(2, "PEPTIDEK", "n[230]PEPTIDEK[357]c[16]", 2, 1384.7968, 15.9945,
                        "N-term(229.1629),8K(229.1629),C-term(-0.9840)", ""));
        IonQuantPrep.Summary summary = new IonQuantPrep(PEAKS, 0.01, 0, "nK").prepare(List.of(new PSMFile(psmFile, 0)),
                tempDir.resolve("masses.txt").toFile());
        assertEquals(1, summary.inPeak);
        assertEquals(1, summary.movedToCTerm);
        assertEquals(1, summary.leftOnLabelSite);
        PSMFile prepped = new PSMFile(psmFile, 0);
        assertEquals("N-term(229.1629),8K(229.1629),C-term(-0.9840)", cell(prepped, 1, "Assigned Modifications"));
        assertEquals("15.9945", cell(prepped, 1, "Delta Mass"));
        assertEquals("", cell(prepped, 1, IonQuantPrep.ASSIGNED_MASS_SHIFT_COL));

        File cLabeled = writeTable("psm2.tsv",
                row(1, "PEPTIDEK", "n[230]PEPTIDEK[357]", 2, 1385.7808, 15.9945, "N-term(229.1629),8K(229.1629)", ""));
        summary = new IonQuantPrep(PEAKS, 0.01, 0, "nKc").prepare(List.of(new PSMFile(cLabeled, 0)),
                tempDir.resolve("masses2.txt").toFile());
        assertEquals(0, summary.inPeak);
        assertEquals(1, summary.leftOnLabelSite);
        assertEquals("N-term(229.1629),8K(229.1629)", cell(new PSMFile(cLabeled, 0), 0, "Assigned Modifications"));
    }

    /** SILAC: the light and heavy PSMs of one peptide and shift get the shift at one site, so IonQuant still pairs them */
    @Test
    public void lightAndHeavyFormsGetTheShiftAtOneSite() throws IOException {
        File psmFile = writeTable("psm.tsv",
                row(1, "PEPTIDEK", "", 2, 927.4549, 15.9945, "", "PEPTIDEk"),
                row(2, "PEPTIDEK", "PEPTIDEK[136]", 2, 935.4691, 15.9945, "8K(8.0142)", "PEPTIDEk"),
                row(3, "PEPTIDEK", "", 2, 927.4549, 14.0160, "", ""),                                  // not localized
                row(4, "PEPTIDEK", "PEPTIDEK[136]", 2, 935.4691, 14.0160, "8K(8.0142)", ""));
        IonQuantPrep.Summary summary = new IonQuantPrep(PEAKS, 0.01, 0, "KR").prepare(List.of(new PSMFile(psmFile, 0)),
                tempDir.resolve("masses.txt").toFile());
        assertEquals(2, summary.movedToCTerm);
        PSMFile prepped = new PSMFile(psmFile, 0);
        assertEquals("C-term(15.9949)", cell(prepped, 0, "Assigned Modifications"));
        assertEquals("8K(8.0142),C-term(15.9949)", cell(prepped, 1, "Assigned Modifications"));
        // the N-terminus carries no SILAC label
        assertEquals("N-term(14.0157)", cell(prepped, 2, "Assigned Modifications"));
        assertEquals("N-term(14.0157),8K(8.0142)", cell(prepped, 3, "Assigned Modifications"));
    }

    @Test
    public void labelSitesAreResiduesAndTermini() {
        IonQuantPrep tmt = new IonQuantPrep(PEAKS, 0.01, 0, "nK");
        assertTrue(tmt.isLabelSite("NKC", 0));                                 // n is the N-terminus
        assertFalse(tmt.isLabelSite("NKC", 1));                                // not asparagine
        assertTrue(tmt.isLabelSite("NKC", 2));
        assertFalse(tmt.isLabelSite("NKC", 4));                                // the C-terminus
        IonQuantPrep cTerm = new IonQuantPrep(PEAKS, 0.01, 0, "kc");
        assertTrue(cTerm.isLabelSite("NKC", 2));                               // a residue in either case
        assertTrue(cTerm.isLabelSite("NKC", 4));                               // c is the C-terminus
        assertFalse(cTerm.isLabelSite("NKC", 3));                              // not cysteine
        assertFalse(new IonQuantPrep(PEAKS, 0.01, 0).isLabelSite("NKC", 2));  // none by default
    }

    @Test
    public void setModifiedPeptideSite() {
        assertEquals("PEPTS[167]IDEK", PSM.setModifiedPeptideSite("", "PEPTSIDEK", 5, 79.9663));
        assertEquals("PEPTS[167]IDEK", PSM.setModifiedPeptideSite("PEPTS[87]IDEK", "PEPTSIDEK", 5, 79.9663));
        assertEquals("n[43]PEPTSIDEK", PSM.setModifiedPeptideSite("PEPTSIDEK", "PEPTSIDEK", 0, 42.0106));
        assertEquals("n[59]AM[147]DCK", PSM.setModifiedPeptideSite("n[43]AM[147]DCK", "AMDCK", 0, 58.0055));
        assertEquals("AMDCK", PSM.setModifiedPeptideSite("n[43]AMDCK", "AMDCK", 0, 0));
        assertEquals("n[43]AMDCK", PSM.setModifiedPeptideSite("n[43]AM[147]DCK", "AMDCK", 2, 0));
        assertEquals("AM[147]DCKc[16]", PSM.setModifiedPeptideSite("AM[147]DCK", "AMDCK", 6, -0.9840));
    }
}
