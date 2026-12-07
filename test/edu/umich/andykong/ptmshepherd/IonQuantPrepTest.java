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
        return writeTableWithHeader(name, HEADER, rows);
    }

    private File writeTableWithHeader(String name, String header, String... rows) throws IOException {
        File f = tempDir.resolve(name).toFile();
        List<String> lines = new ArrayList<>();
        lines.add(header);
        lines.addAll(Arrays.asList(rows));
        Files.write(f.toPath(), lines, StandardCharsets.UTF_8);
        return f;
    }

    /** A psm.tsv as a previous prep wrote it, with its Assigned Mass Shift column after Assigned Modifications */
    private File writePreparedTable(String name, String... rows) throws IOException {
        return writeTableWithHeader(name, HEADER.replace("Assigned Modifications", "Assigned Modifications\t" + IonQuantPrep.ASSIGNED_MASS_SHIFT_COL), rows);
    }

    private static String preparedRow(int scan, String peptide, String modPep, int charge, double calcMass, double delta,
                                       String assignedMods, String assignedMassShift, String localization) {
        return row(scan, peptide, modPep, charge, calcMass, delta, assignedMods + "\t" + assignedMassShift, localization);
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
        assertEquals(2, summary.movedToFreeSite);
        assertEquals(0, summary.noFreeSite);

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

        // a shift localized to a site that has a mod already is not summed with it: it goes to the next site with none
        assertEquals("2M(15.9949),3D(14.0157),4C(57.0215)", cell(prepped, 4, "Assigned Modifications"));
        assertEquals("3D(14.0157)", cell(prepped, 4, IonQuantPrep.ASSIGNED_MASS_SHIFT_COL));
        assertEquals("AM[147]D[129]CK", cell(prepped, 4, "Modified Peptide"));

        // without localization, the N-terminus, or as it has a mod here, the next site
        assertEquals("N-term(42.0106),1A(15.9949)", cell(prepped, 5, "Assigned Modifications"));
        assertEquals("1A(15.9949)", cell(prepped, 5, IonQuantPrep.ASSIGNED_MASS_SHIFT_COL));
        assertEquals("n[43]A[87]CDEFK", cell(prepped, 5, "Modified Peptide"));
        assertEquals(753.3100 + 15.9949, Double.parseDouble(cell(prepped, 5, "Calculated Peptide Mass")), TOL);

        // outside all peaks: its own delta mass
        assertEquals("1G(123.4567)", cell(prepped, 6, "Assigned Modifications"));
        assertEquals(0.0, Double.parseDouble(cell(prepped, 6, "Delta Mass")), TOL);

        // a row whose masses do not add up is not touched
        assertEquals("", cell(prepped, 7, "Assigned Modifications"));
        assertEquals("79.9660", cell(prepped, 7, "Delta Mass"));

        // every mass shift written to Assigned Modifications
        assertEquals(List.of("14.0157", "15.9949", "79.9663", "123.4567"), Files.readAllLines(massList.toPath()));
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
        // the methyl peak is gone too: its own mass, still at D3, the next site after the oxidized M2
        assertEquals("2M(15.9949),3D(14.0160),4C(57.0215)", cell(prepped, 4, "Assigned Modifications"));
        assertEquals("3D(14.0160)", cell(prepped, 4, IonQuantPrep.ASSIGNED_MASS_SHIFT_COL));
        assertEquals(List.of("14.0160", "15.9949", "79.9655", "123.4567"),
                Files.readAllLines(tempDir.resolve("masses.txt")));
    }

    @Test
    public void shiftCancellingAModRemovesItAndReadingBackRestoresIt() throws IOException {
        // a loss of the oxidation already on M2: the oxidation is removed, not written next to its own loss
        File psmFile = writeTable("psm.tsv",
                row(1, "AMDCK", "AM[147]DCK", 2, 640.2302, -15.9945, "2M(15.9949),4C(57.0215)", "AmDCK"));
        double[][] peaks = {{-15.9949, 0.0}, {-16.0049, -0.01}, {-15.9849, 0.01}};
        IonQuantPrep.Summary summary = new IonQuantPrep(peaks, 0.01, 0).prepare(List.of(new PSMFile(psmFile, 0)),
                tempDir.resolve("masses.txt").toFile());
        assertEquals(1, summary.cancelledMod);
        assertEquals(0, summary.movedToFreeSite);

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
        // Philosopher lists mods by site label as text, not position: the shift localized to C12 goes to A13, which is
        // listed between 12C and 14C. Masses past ~1000 Da are beyond a float's 4 decimals.
        File psmFile = writeTable("psm.tsv",
                row(1, "ACDCAAAAAAACACK", "", 2, 3456.7891, 14.0160, "12C(57.0215),14C(57.0215),2C(57.0215),4C(57.0215)", "ACDCAAAAAAAcACK"),
                row(2, "GGGGK", "", 1, 374.1907, 397.2798, "", "gGGGK"));
        PSMFile original = new PSMFile(psmFile, 0);
        new IonQuantPrep(PEAKS, 0.01, 0).prepare(List.of(original), tempDir.resolve("masses.txt").toFile());

        PSMFile prepped = new PSMFile(psmFile, 0);
        assertEquals("12C(57.0215),13A(14.0157),14C(57.0215),2C(57.0215),4C(57.0215)", cell(prepped, 0, "Assigned Modifications"));
        assertEquals("3470.8048", cell(prepped, 0, "Calculated Peptide Mass"));
        assertEquals("1736.4097", cell(prepped, 0, "Calculated M/Z"));
        assertEquals("0.0003", cell(prepped, 0, "Delta Mass"));
        assertEquals("1G(397.2798)", cell(prepped, 1, "Assigned Modifications"));
        assertEquals("772.4778", cell(prepped, 1, "Calculated M/Z"));
        assertEquals("0.0000", cell(prepped, 1, "Delta Mass"));

        PSMFile unprepped = new PSMFile(writeTable("unprepped.tsv",
                row(1, "ACDCAAAAAAACACK", "", 2, 3456.7891, 14.0160, "12C(57.0215),14C(57.0215),2C(57.0215),4C(57.0215)", "ACDCAAAAAAAcACK"),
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
    public void tmtLabeledSitesAreNeverGivenAShift() throws IOException {
        // TMT at every N-terminus and K: a shift never goes on a label, which would leave e.g. N-term(245.1578). Labels
        // that are on every PSM are found by their mods alone, with no ionquant_prep_label_sites.
        String[] rows = {
                row(1, "PEPTIDEK", "n[230]PEPTIDEK[357]", 2, 1385.7807, 15.9945, "N-term(229.1629),8K(229.1629)", ""),
                row(2, "KPEPTIDEK", "n[230]K[357]PEPTIDEK[357]", 2, 1743.0386, 15.9945, "N-term(229.1629),1K(229.1629),9K(229.1629)", ""),
                row(3, "PEPTIDEK", "n[230]PEPTIDEK[357]", 2, 1385.7807, 15.9945, "N-term(229.1629),8K(229.1629)", "PEPTIDEk"),
                row(4, "PEPTIDEK", "n[230]PEPTIDEK[357]", 2, 1385.7807, 15.9945, "N-term(229.1629),8K(229.1629)", "PEPtIDEK"),
                row(5, "CK", "n[230]C[160]K[357]c[16]", 1, 600.0000, 15.9945, "N-term(229.1629),1C(57.0215),2K(229.1629),C-term(-0.9840)", "")};
        File psmFile = writeTable("psm.tsv", rows);
        IonQuantPrep.Summary summary = new IonQuantPrep(PEAKS, 0.01, 0).prepare(List.of(new PSMFile(psmFile, 0)),
                tempDir.resolve("masses.txt").toFile());
        assertEquals(3, summary.movedToFreeSite);
        assertEquals(1, summary.noFreeSite);
        assertEquals(4, summary.inPeak);

        PSMFile prepped = new PSMFile(psmFile, 0);
        // not localized: the N-terminus is labeled, so the next site
        assertEquals("N-term(229.1629),1P(15.9949),8K(229.1629)", cell(prepped, 0, "Assigned Modifications"));
        assertEquals("1P(15.9949)", cell(prepped, 0, IonQuantPrep.ASSIGNED_MASS_SHIFT_COL));
        assertEquals("n[230]P[113]EPTIDEK[357]", cell(prepped, 0, "Modified Peptide"));
        assertEquals(1385.7807 + 15.9949, Double.parseDouble(cell(prepped, 0, "Calculated Peptide Mass")), TOL);
        assertEquals(-0.0004, Double.parseDouble(cell(prepped, 0, "Delta Mass")), TOL);
        // the N-terminus and K1 are labeled: P2
        assertEquals("N-term(229.1629),1K(229.1629),2P(15.9949),9K(229.1629)", cell(prepped, 1, "Assigned Modifications"));
        assertEquals("n[230]K[357]P[113]EPTIDEK[357]", cell(prepped, 1, "Modified Peptide"));
        // localized to the labeled C-terminal K: the site after it is the C-terminus
        assertEquals("N-term(229.1629),8K(229.1629),C-term(15.9949)", cell(prepped, 2, "Assigned Modifications"));
        assertEquals("C-term(15.9949)", cell(prepped, 2, IonQuantPrep.ASSIGNED_MASS_SHIFT_COL));
        assertEquals("n[230]PEPTIDEK[357]c[33]", cell(prepped, 2, "Modified Peptide"));
        // localized to a residue with no mod: there
        assertEquals("N-term(229.1629),4T(15.9949),8K(229.1629)", cell(prepped, 3, "Assigned Modifications"));
        // every site has a mod: left without its shift
        assertEquals("N-term(229.1629),1C(57.0215),2K(229.1629),C-term(-0.9840)", cell(prepped, 4, "Assigned Modifications"));
        assertEquals("", cell(prepped, 4, IonQuantPrep.ASSIGNED_MASS_SHIFT_COL));
        assertEquals("15.9945", cell(prepped, 4, "Delta Mass"));

        // read back as before the prep (a C-terminal shift included), and prepared again alike
        PSMFile unprepped = new PSMFile(writeTable("unprepped.tsv", rows), 0);
        for (int i = 0; i < rows.length; i++) {
            PSM before = unprepped.psms.get(i);
            PSM after = prepped.psms.get(i);
            assertEquals(before.printAssignedMods(), after.printAssignedMods(), "mods of row " + i);
            assertEquals(before.getModifiedPeptide(), after.getModifiedPeptide(), "modified peptide of row " + i);
            assertEquals(before.getDMass(), after.getDMass(), TOL, "delta mass of row " + i);
            assertEquals(before.getBaseCalcPepMass(), after.getBaseCalcPepMass(), TOL, "peptide mass of row " + i);
        }
        List<String> once = Files.readAllLines(psmFile.toPath());
        new IonQuantPrep(PEAKS, 0.01, 0).prepare(List.of(prepped), tempDir.resolve("masses.txt").toFile());
        assertEquals(once, Files.readAllLines(psmFile.toPath()));
    }

    @Test
    public void tablesPreparedByEarlierVersionsArePreparedAnew() throws IOException {
        // As earlier versions prepared tables: a shift summed with the TMT label at the N-terminus, and a loss of an
        // oxidation that cancelled it out (as this version does too)
        File psmFile = writePreparedTable("psm.tsv",
                preparedRow(1, "PEPTIDEK", "n[246]PEPTIDEK[357]", 2, 1385.7807 + 15.9949, -0.0004,
                        "N-term(245.1578),8K(229.1629)", "N-term(15.9949)", ""),
                preparedRow(2, "AMDCK", "n[43]AMDCK", 2, 682.2408 - 15.9949, 0.0004,
                        "N-term(42.0106),4C(57.0215)", "2M(-15.9949)", "AmDCK"));

        // read back as the table was before that prep; a cancelled mod goes back where Philosopher lists it
        PSMFile read = new PSMFile(psmFile, 0);
        assertEquals("N-term(229.1629),8K(229.1629)", read.psms.get(0).printAssignedMods());
        assertEquals(15.9945, read.psms.get(0).getDMass(), TOL);
        assertEquals(1385.7807, read.psms.get(0).getBaseCalcPepMass(), TOL);
        assertEquals("n[230]PEPTIDEK[357]", read.psms.get(0).getModifiedPeptide());
        assertEquals("N-term(42.0106),2M(15.9949),4C(57.0215)", read.psms.get(1).printAssignedMods());
        assertEquals(-15.9945, read.psms.get(1).getDMass(), TOL);
        assertEquals("n[43]AM[147]DCK", read.psms.get(1).getModifiedPeptide());

        // preparing it again moves the shift off the label to the next free site, and cancels the oxidation again
        double[][] peaks = {{-15.9949, 0.0, 15.9949}, {-16.0049, -0.01, 15.9849}, {-15.9849, 0.01, 16.0049}};
        new IonQuantPrep(peaks, 0.01, 0).prepare(List.of(read), tempDir.resolve("masses.txt").toFile());
        PSMFile prepped = new PSMFile(psmFile, 0);
        assertEquals("N-term(229.1629),1P(15.9949),8K(229.1629)", cell(prepped, 0, "Assigned Modifications"));
        assertEquals("1P(15.9949)", cell(prepped, 0, IonQuantPrep.ASSIGNED_MASS_SHIFT_COL));
        assertEquals("n[230]P[113]EPTIDEK[357]", cell(prepped, 0, "Modified Peptide"));
        assertEquals(1385.7807 + 15.9949, Double.parseDouble(cell(prepped, 0, "Calculated Peptide Mass")), TOL);
        assertEquals("N-term(42.0106),4C(57.0215)", cell(prepped, 1, "Assigned Modifications"));
        assertEquals("2M(-15.9949)", cell(prepped, 1, IonQuantPrep.ASSIGNED_MASS_SHIFT_COL));
        assertEquals("n[43]AMDCK", cell(prepped, 1, "Modified Peptide"));
        assertEquals("N-term(42.0106),2M(15.9949),4C(57.0215)", new PSMFile(psmFile, 0).psms.get(1).printAssignedMods());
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

    private static final double OXIDATION = 15.9949;

    @Test
    public void siteIsThePsmsOwnLocalizationOrNTerm() {
        IonQuantPrep prep = new IonQuantPrep(PEAKS, 0.01, 0);
        List<Mod> none = List.of();
        assertEquals(4, prep.placementSite("PEPtI", "PEPTI", none, OXIDATION, 0.01));
        assertEquals(1, prep.placementSite("pePti", "PEPTI", none, OXIDATION, 0.01));   // a tie goes to the first
        assertEquals(0, prep.placementSite("PEPTI", "PEPTI", none, OXIDATION, 0.01));   // not localized
        assertEquals(0, prep.placementSite("", "PEPTI", none, OXIDATION, 0.01));
        assertEquals(0, prep.placementSite(null, "PEPTI", none, OXIDATION, 0.01));
        assertEquals(0, prep.placementSite("PEPtIK", "PEPTI", none, OXIDATION, 0.01));  // not this peptide's
    }

    @Test
    public void siteIsNeverOneWithAMod() {
        IonQuantPrep prep = new IonQuantPrep(PEAKS, 0.01, 0);
        // PEPTIDEK, TMT-labeled at the N-terminus and K8
        List<Mod> tmt = List.of(new Mod(0, 229.1629f), new Mod(8, 229.1629f));
        assertEquals(1, prep.placementSite("", "PEPTIDEK", tmt, OXIDATION, 0.01));          // the site after the N-terminus
        assertEquals(4, prep.placementSite("PEPtIDEK", "PEPTIDEK", tmt, OXIDATION, 0.01));  // the localized site is free
        assertEquals(9, prep.placementSite("PEPTIDEk", "PEPTIDEK", tmt, OXIDATION, 0.01));  // the site after K8: C-terminus
        assertEquals(1, prep.placementSite("pEPTIDEk", "PEPTIDEK", tmt, OXIDATION, 0.01));  // a tie: the first free one

        // and phosphorylated at T4
        List<Mod> tmtPhospho = List.of(new Mod(0, 229.1629f), new Mod(4, 79.9663f), new Mod(8, 229.1629f));
        assertEquals(6, prep.placementSite("PEPtIdEk", "PEPTIDEK", tmtPhospho, OXIDATION, 0.01)); // the next tied site first
        assertEquals(5, prep.placementSite("PEPtIDEk", "PEPTIDEK", tmtPhospho, OXIDATION, 0.01)); // then the sites after T4
        assertEquals(0, IonQuantPrep.preferredSite("", "PEPTIDEK"));
        assertEquals(4, IonQuantPrep.preferredSite("PEPtIdEk", "PEPTIDEK"));

        // with the C-terminus taken too: back from K8 toward the N-terminus, not round to the N-terminus
        List<Mod> tmtAmidated = List.of(new Mod(0, 229.1629f), new Mod(8, 229.1629f), new Mod(9, -0.984f));
        assertEquals(7, prep.placementSite("PEPTIDEk", "PEPTIDEK", tmtAmidated, OXIDATION, 0.01));
        assertEquals(1, prep.placementSite("", "PEPTIDEK", tmtAmidated, OXIDATION, 0.01));
        assertEquals(List.of(4, 6, 5, 7, 8, 9, 3, 2, 1, 0), IonQuantPrep.candidateSites("PEPtIdEK", "PEPTIDEK"));
        assertEquals(List.of(0, 1, 2, 3), IonQuantPrep.candidateSites("", "CK"));
        // no free site
        assertEquals(-1, prep.placementSite("", "CK", List.of(new Mod(0, 229.1629f), new Mod(1, 57.0215f), new Mod(2, 229.1629f), new Mod(3, -0.984f)), OXIDATION, 0.01));
    }

    @Test
    public void siteIsNeverALabelSiteWhetherOrNotItHasALabel() {
        List<Mod> none = List.of();
        // TMT: the N-terminus and K1
        IonQuantPrep tmt = new IonQuantPrep(PEAKS, 0.01, 0, "nK");
        assertEquals(2, tmt.placementSite("", "KPEPTIDEK", none, OXIDATION, 0.01));
        // SILAC: K and R, here on a light peptide, which has no label on them
        IonQuantPrep silac = new IonQuantPrep(PEAKS, 0.01, 0, "KR");
        assertEquals(5, silac.placementSite("PEPkTIDER", "PEPKTIDER", none, OXIDATION, 0.01));
        assertEquals(10, silac.placementSite("PEPKTIDEr", "PEPKTIDER", none, OXIDATION, 0.01));
        assertEquals(0, silac.placementSite("", "PEPKTIDER", none, OXIDATION, 0.01));       // the N-terminus is no SILAC label site
        // with c a label site, back toward the N-terminus
        IonQuantPrep cLabel = new IonQuantPrep(PEAKS, 0.01, 0, "KRc");
        assertEquals(8, cLabel.placementSite("PEPKTIDEr", "PEPKTIDER", none, OXIDATION, 0.01));
    }

    @Test
    public void shiftThatIsTheLossOfAModCancelsIt() {
        IonQuantPrep prep = new IonQuantPrep(PEAKS, 0.01, 0);
        List<Mod> oxidized = List.of(new Mod(2, 15.9949f), new Mod(4, 57.0215f));                    // AMDCK
        assertEquals(2, prep.placementSite("AmDCK", "AMDCK", oxidized, -15.9945, 0.01));  // within the tolerance
        assertEquals(2, prep.placementSite("", "AMDCK", oxidized, -15.9949, 0.01));       // not localized: not at the N-terminus
        assertEquals(2, prep.placementSite("AMdCK", "AMDCK", oxidized, -15.9949, 0.01));  // localized elsewhere: not next to it
        // farther than the tolerance from cancelling it: a mod of its own, at the next free site
        assertEquals(3, prep.placementSite("AmDCK", "AMDCK", oxidized, -15.9800, 0.01));

        // a lost label is cancelled too: the localized one of two, or the first one
        List<Mod> tmt = List.of(new Mod(0, 229.1629f), new Mod(8, 229.1629f));
        assertEquals(0, prep.placementSite("", "PEPTIDEK", tmt, -229.1629, 0.01));
        assertEquals(8, prep.placementSite("PEPTIDEk", "PEPTIDEK", tmt, -229.1629, 0.01));
        // on a label site as well: a heavy SILAC PSM whose shift makes it light
        IonQuantPrep silac = new IonQuantPrep(PEAKS, 0.01, 0, "KR");
        assertEquals(8, silac.placementSite("PEPTIDEk", "PEPTIDEK", List.of(new Mod(8, 8.0142f)), -8.0142, 0.01));
    }

    @Test
    public void writingAShiftOnASiteWithAModIsRefusedUnlessItCancelsIt() throws IOException {
        PSMFile table = new PSMFile(writeTable("psm.tsv",
                row(1, "PEPTIDEK", "n[230]PEPTIDEK[357]", 2, 1385.7807, 15.9945, "N-term(229.1629),8K(229.1629)", "")), 0);
        PSM psm = table.psms.get(0);
        assertThrows(IllegalArgumentException.class, () -> psm.writeForQuant(0, 15.9949f, table.dMassCol,
                table.peptideCalcMassCol, table.calcMZcol, table.assignedModCol, table.modPeptideCol));
        psm.writeForQuant(0, -229.1629f, table.dMassCol, table.peptideCalcMassCol, table.calcMZcol, table.assignedModCol, table.modPeptideCol);
        assertEquals("8K(229.1629)", psm.getColumnValue(table.assignedModCol));
        assertEquals("PEPTIDEK[357]", psm.getColumnValue(table.modPeptideCol));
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

    /** TMT: a shift on the N-terminus or a K, which carry the label, goes to the next free site; one on another residue stays */
    @Test
    public void shiftsOnLabelSitesGoToTheNextFreeSite() throws IOException {
        File psmFile = writeTable("psm.tsv",
                row(1, "PEPTIDEK", "n[230]PEPTIDEK[357]", 2, 1385.7808, 15.9945, "N-term(229.1629),8K(229.1629)", ""),           // not localized
                row(2, "PEPTIDEK", "n[230]PEPTIDEK[357]", 2, 1385.7808, 14.0160, "N-term(229.1629),8K(229.1629)", "PEPTIDEk"),   // the K
                row(3, "PEPTSIDEK", "n[230]PEPTSIDEK[357]", 2, 1472.8128, 79.9660, "N-term(229.1629),9K(229.1629)", "PEPTsIDEK")); // S5
        IonQuantPrep.Summary summary = new IonQuantPrep(PEAKS, 0.01, 0, "nK").prepare(List.of(new PSMFile(psmFile, 0)),
                tempDir.resolve("masses.txt").toFile());
        assertEquals(3, summary.inPeak);
        assertEquals(2, summary.movedToFreeSite);
        assertEquals(0, summary.noFreeSite);

        PSMFile prepped = new PSMFile(psmFile, 0);
        // not localized: the N-terminus is a label site, so P1
        assertEquals("N-term(229.1629),1P(15.9949),8K(229.1629)", cell(prepped, 0, "Assigned Modifications"));
        assertEquals("1P(15.9949)", cell(prepped, 0, IonQuantPrep.ASSIGNED_MASS_SHIFT_COL));
        assertEquals("n[230]P[113]EPTIDEK[357]", cell(prepped, 0, "Modified Peptide"));
        assertEquals(1385.7808 + 15.9949, Double.parseDouble(cell(prepped, 0, "Calculated Peptide Mass")), TOL);
        // localized to K8: the site after it is the C-terminus
        assertEquals("N-term(229.1629),8K(229.1629),C-term(14.0157)", cell(prepped, 1, "Assigned Modifications"));
        assertEquals("n[230]PEPTIDEK[357]c[31]", cell(prepped, 1, "Modified Peptide"));
        assertEquals("N-term(229.1629),5S(79.9663),9K(229.1629)", cell(prepped, 2, "Assigned Modifications"));
        // read back, the shift written is the delta mass again
        assertEquals(15.9945, prepped.psms.get(0).getDMass(), TOL);
        assertEquals(14.0160, prepped.psms.get(1).getDMass(), TOL);
    }

    /** A PSM with no free site for its shift (each site has a mod or can carry a label) is left as it was */
    @Test
    public void aShiftWithNoSiteToGoToIsLeftOut() throws IOException {
        String[] rows = {
                row(1, "CK", "n[230]C[160]K[357]", 1, 600.0000, 15.9945, "N-term(229.1629),1C(57.0215),2K(229.1629)", ""),
                row(2, "CK", "n[230]C[160]K[357]", 1, 600.0000, 15.9945, "N-term(229.1629),1C(57.0215),2K(229.1629)", "Ck")};
        File cLabeled = writeTable("psm.tsv", rows);
        IonQuantPrep.Summary summary = new IonQuantPrep(PEAKS, 0.01, 0, "nKc").prepare(List.of(new PSMFile(cLabeled, 0)),
                tempDir.resolve("masses.txt").toFile());
        assertEquals(0, summary.inPeak);
        assertEquals(2, summary.noFreeSite);
        PSMFile prepped = new PSMFile(cLabeled, 0);
        for (int i = 0; i < 2; i++) {
            assertEquals("N-term(229.1629),1C(57.0215),2K(229.1629)", cell(prepped, i, "Assigned Modifications"));
            assertEquals("15.9945", cell(prepped, i, "Delta Mass"));
            assertEquals("", cell(prepped, i, IonQuantPrep.ASSIGNED_MASS_SHIFT_COL));
        }

        // with the C-terminus no label site, it takes the shift
        File psmFile = writeTable("psm2.tsv", rows);
        summary = new IonQuantPrep(PEAKS, 0.01, 0, "nK").prepare(List.of(new PSMFile(psmFile, 0)),
                tempDir.resolve("masses2.txt").toFile());
        assertEquals(2, summary.inPeak);
        assertEquals(0, summary.noFreeSite);
        prepped = new PSMFile(psmFile, 0);
        for (int i = 0; i < 2; i++) {
            assertEquals("N-term(229.1629),1C(57.0215),2K(229.1629),C-term(15.9949)", cell(prepped, i, "Assigned Modifications"));
        }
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
        assertEquals(2, summary.movedToFreeSite);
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
