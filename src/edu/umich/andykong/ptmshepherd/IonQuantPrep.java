/*
 *    Copyright 2022 University of Michigan
 *
 *    Licensed under the Apache License, Version 2.0 (the "License");
 *    you may not use this file except in compliance with the License.
 *    You may obtain a copy of the License at
 *
 *        http://www.apache.org/licenses/LICENSE-2.0
 *
 *    Unless required by applicable law or agreed to in writing, software
 *    distributed under the License is distributed on an "AS IS" BASIS,
 *    WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 *    See the License for the specific language governing permissions and
 *    limitations under the License.
 */

package edu.umich.andykong.ptmshepherd;

import edu.umich.andykong.ptmshepherd.core.FastLocator;

import java.io.File;
import java.io.IOException;
import java.io.PrintWriter;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.TreeSet;

/**
 * Prepares open search PSM tables for quantification with IonQuant (prep_for_ionquant).
 * <p>
 * IonQuant identifies an ion by its peptide, the masses in Assigned Modifications and its charge, and traces it at the
 * Calculated M/Z. Neither includes the delta mass of an open search, so every mass-shifted PSM is quantified as its
 * unmodified peptide. This writes each PSM's mass shift into its row as a modification:
 * <ul>
 *     <li>a delta mass in a detected peak becomes the peak apex, so all PSMs of a mass shift share one mass;
 *     a delta mass outside every peak keeps its own mass, which is still the mass of its precursor</li>
 *     <li>a delta mass that is no modification (the zero peak, or a precursor isotope error) adds no mod: its PSM is of
 *     the unmodified peptide</li>
 *     <li>the mass is placed at the site MSFragger localized that PSM's delta mass to (its MSFragger Localization; the
 *     first of tied best sites), or at the N-terminus if it was not localized. It is added to a mod already at that
 *     site, as a site has one mass in Assigned Modifications.</li>
 *     <li>a site that can carry a label (ionquant_prep_label_sites: the N-terminus and K for TMT, K and R for SILAC)
 *     takes no mass shift, as the label would no longer be found by its mass: TMT-Integrator would take the PSM for
 *     unlabeled, and IonQuant would not pair its light and heavy forms. The shift goes to the C-terminus instead, alike
 *     for every label state of a peptide; a PSM whose C-terminus is a label site or has a mod is left as it was.</li>
 *     <li>the masses written are kept {@link #MIN_MASS_SPACING} apart, which IonQuant needs of its --modlist</li>
 *     <li>the row's Assigned Modifications, Modified Peptide, Calculated Peptide Mass, Calculated M/Z and Delta Mass
 *     (the residual left after the shift) are rewritten, and the shift is recorded in {@link #ASSIGNED_MASS_SHIFT_COL}.
 *     A later run reads that column to take the shift back out, so re-running PTM-Shepherd on a prepared table analyzes
 *     the original delta masses</li>
 * </ul>
 * IonQuant only accepts mod masses that are in its --modlist file when it is given one (as FragPipe does). The masses
 * written are saved to {@link #MASS_LIST_NAME}, one per line, to be appended to that list.
 */
public class IonQuantPrep {

	public static final String ASSIGNED_MASS_SHIFT_COL = "Assigned Mass Shift";
	public static final String MASS_LIST_NAME = "ionquant_mod_masses.txt";

	static final double C13_DELTA = 1.0033548;
	/* precursor isotope errors (in C13 peaks) whose delta masses are not modifications, as PeakAnnotator annotates them */
	static final int[] ISOTOPE_ERRORS = {-1, 0, 1, 2, 3};
	/* IonQuant treats mod masses closer than this as one (GetTheoMass.ModMass.threshold): of two such masses in its
	 * --modlist it keeps one, and it stops on a mod whose mass is not this close to one it kept */
	static final double IONQUANT_MASS_RESOLUTION = 0.001;
	/* Least spacing of the mod masses written. IonQuant drops masses of its list in a chain (each one close to the next),
	 * which can leave a mass written to the table with none close enough. Masses this far apart are never close to each
	 * other nor both close to a third. A mass closer than this to one already written (or in the tables) is written as
	 * that one instead: the shift is then up to 0.002 Da off, and the residual delta mass takes the difference. */
	static final double MIN_MASS_SPACING = 2 * IONQUANT_MASS_RESOLUTION;
	/* most a PSM's peptide mass plus delta mass may differ from its observed mass for its row to be rewritten */
	static final double MAX_MASS_INCONSISTENCY = 0.01;

	private final double[][] peakBounds;
	private final FastLocator locator;
	private final double precursorTol;
	private final int precursorUnits;
	/* the sites that can carry a label, which take no mass shift: residues in upper case, n and c the peptide termini */
	private final String labelSites;

	/** Counts of what happened to the PSMs, for the log and tests */
	public static class Summary {
		public int inPeak, outsidePeaks, unmodified, inconsistent, snapped, tables, massesWritten;
		/* of the PSMs with a mass shift: those moved off a label site to the C-terminus, and those left as they were
		 * because their C-terminus could not take it either */
		public int movedToCTerm, leftOnLabelSite;
	}

	/** The PSMs of one ion as written: the same peptide, mods, mass shift and site. They are written alike. */
	private static class Ion {
		final PSM example;
		final float massShift;
		final int site;
		final double siteMass; // mass at the site before spacing: the mass shift plus the mod already there
		int psmCount = 0;
		float writtenShift;    // mass moved from the delta mass into the peptide mass
		float writtenSiteMass; // the site's mass in Assigned Modifications

		Ion(PSM example, float massShift, int site) {
			this.example = example;
			this.massShift = massShift;
			this.site = site;
			this.siteMass = PSM.round4((double) example.modMassAt(site) + massShift);
		}
	}

	/**
	 * @param peakBounds     peak apexes, lower and upper bounds ({@link edu.umich.andykong.ptmshepherd.peakpicker.PeakSummary#readPeakBounds})
	 * @param precursorTol   precursor_tol
	 * @param precursorUnits precursor_mass_units, 0 = Da, 1 = ppm
	 */
	public IonQuantPrep(double[][] peakBounds, double precursorTol, int precursorUnits) {
		this(peakBounds, precursorTol, precursorUnits, "");
	}

	/**
	 * @param labelSites ionquant_prep_label_sites: the sites that can carry a label, which take no mass shift, as residue
	 *                   letters, with n and c for the peptide N- and C-terminus (e.g. "nK" for TMT, "KR" for SILAC);
	 *                   empty or null for none
	 */
	public IonQuantPrep(double[][] peakBounds, double precursorTol, int precursorUnits, String labelSites) {
		this.peakBounds = peakBounds;
		// FastLocator cannot index an empty peak list
		this.locator = peakBounds[0].length == 0 ? null : new FastLocator(peakBounds, precursorTol, precursorUnits);
		this.precursorTol = precursorTol;
		this.precursorUnits = precursorUnits;
		this.labelSites = labelSites == null ? "" : labelSites.trim();
	}

	/**
	 * Whether a site of {@code peptide} can carry a label: position 0 is the N-terminus (n), peptide length + 1 the
	 * C-terminus (c), any other its residue. A residue letter matches in either case, but n and c are the termini.
	 */
	boolean isLabelSite(String peptide, int position) {
		if (position == 0)
			return labelSites.indexOf('n') >= 0;
		if (position == peptide.length() + 1)
			return labelSites.indexOf('c') >= 0;
		char residue = Character.toUpperCase(peptide.charAt(position - 1));
		for (char s : labelSites.toCharArray()) {
			if (s != 'n' && s != 'c' && Character.toUpperCase(s) == residue)
				return true;
		}
		return false;
	}

	/**
	 * Prepares the PSM tables, saves them in place and writes the mass list. All tables are prepared together because
	 * IonQuant quantifies the ions of every experiment together: a mass shift must be written alike in all of them.
	 * @param tables   PSM tables, as loaded and annotated by this run
	 * @param massList where to write the mod masses to append to IonQuant's --modlist
	 */
	public Summary prepare(List<PSMFile> tables, File massList) {
		Summary summary = new Summary();
		for (PSMFile table : tables) {
			checkColumns(table);
		}

		/* Each PSM's ion (null if it gets no mass shift): its mass shift at the site its own localization gives */
		Map<PSMFile, Ion[]> psmIons = new HashMap<>();
		Map<String, Ion> ions = new HashMap<>();
		TreeSet<Double> tableModMasses = new TreeSet<>();
		for (PSMFile table : tables) {
			Ion[] tableIons = new Ion[table.psms.size()];
			for (int i = 0; i < table.psms.size(); i++) {
				PSM psm = table.psms.get(i);
				for (Mod mod : psm.getAssignedMods()) {
					tableModMasses.add(PSM.round4(mod.mass));
				}
				if (!isConsistent(table, psm)) {
					summary.inconsistent++;
					continue;
				}
				int peak = locator == null ? -1 : locator.getIndex(psm.getDMass());
				Float massShift = massShift(psm.getDMass(), peak == -1 ? null : peakBounds[0][peak], toleranceDa(psm));
				if (massShift == null) {
					summary.unmodified++;
					continue;
				}
				String localization = table.msfraggerLocalizationCol == -1 ? "" : psm.getColumnValue(table.msfraggerLocalizationCol);
				int localized = localizedSite(localization, psm.getPeptide());
				// a label site takes no shift: the C-terminus does, unless it is a label site too or has a mod
				int cTerm = psm.getPeptide().length() + 1;
				boolean onLabelSite = isLabelSite(psm.getPeptide(), localized);
				if (onLabelSite && (isLabelSite(psm.getPeptide(), cTerm) || Math.abs(psm.modMassAt(cTerm)) >= 0.0005)) {
					summary.leftOnLabelSite++;
					continue;
				}
				if (onLabelSite)
					summary.movedToCTerm++;
				int site = onLabelSite ? cTerm : localized;
				if (peak == -1)
					summary.outsidePeaks++;
				else
					summary.inPeak++;
				Ion ion = ions.computeIfAbsent(psm.getPeptide() + "|" + psm.printAssignedMods() + "|" + massShift + "|" + site,
						k -> new Ion(psm, massShift, site));
				ion.psmCount++;
				tableIons[i] = ion;
			}
			psmIons.put(table, tableIons);
		}

		/* The masses written, spaced from each other */
		Map<Double, Integer> psmsBySiteMass = new HashMap<>();
		for (Ion ion : ions.values()) {
			psmsBySiteMass.merge(ion.siteMass, ion.psmCount, Integer::sum);
		}
		Map<Double, Double> spacedMasses = spaceMasses(psmsBySiteMass, tableModMasses);
		TreeSet<Double> massesWritten = new TreeSet<>();
		for (Ion ion : ions.values()) {
			double siteMass = spacedMasses.get(ion.siteMass);
			if (siteMass != ion.siteMass)
				summary.snapped += ion.psmCount;
			ion.writtenSiteMass = PSM.roundTo4Decimals(siteMass);
			ion.writtenShift = PSM.roundTo4Decimals(siteMass - ion.example.modMassAt(ion.site));
			if (Math.abs(siteMass) >= 0.0005)
				massesWritten.add(siteMass);
		}

		/* Write the rows, the assigned mass shift column, and the tables */
		for (PSMFile table : tables) {
			Ion[] tableIons = psmIons.get(table);
			ArrayList<Integer> lineNums = new ArrayList<>(table.psms.size());
			ArrayList<String> shiftStrs = new ArrayList<>(table.psms.size());
			for (int i = 0; i < table.psms.size(); i++) {
				PSM psm = table.psms.get(i);
				lineNums.add(psm.lineNum);
				Ion ion = tableIons[i];
				if (ion != null) {
					psm.writeForQuant(ion.site, ion.writtenShift, ion.writtenSiteMass, table.dMassCol, table.peptideCalcMassCol, table.calcMZcol, table.assignedModCol, table.modPeptideCol);
					shiftStrs.add(psm.siteLabel(ion.site) + String.format(Locale.ROOT, "(%.4f)", ion.writtenShift));
				} else if (isConsistent(table, psm)) {
					psm.writeForQuant(0, null, 0, table.dMassCol, table.peptideCalcMassCol, table.calcMZcol, table.assignedModCol, table.modPeptideCol);
					shiftStrs.add("");
				} else {
					// a row not rewritten keeps any assigned mass shift it has: reading it back gives this run's state
					shiftStrs.add(table.assignedMassShiftCol == -1 ? "" : psm.getColumnValue(table.assignedMassShiftCol));
				}
			}

			if (table.assignedMassShiftCol == -1)
				table.addColumn(table.assignedModCol + 1, ASSIGNED_MASS_SHIFT_COL, lineNums, shiftStrs);
			else
				table.addColumn(table.assignedMassShiftCol, ASSIGNED_MASS_SHIFT_COL, lineNums, shiftStrs);
			PSMFile.save(table.fname, table.headers, table.psms, true);
			summary.tables++;
		}

		writeMassList(massesWritten, massList);
		summary.massesWritten = massesWritten.size();
		return summary;
	}

	/**
	 * The mass to write for each site mass, so that the masses written are at least {@link #MIN_MASS_SPACING} apart.
	 * Masses are taken in order of how many PSMs have them (then by mass), and one too close to a mass taken before,
	 * or to a mass the tables already have, is written as that mass. One too close to 0 is written as 0, so a shift
	 * that cancels a mod out removes it rather than leaving a mod of a few mDa.
	 * @param psmsBySiteMass site masses, with how many PSMs have each
	 * @param fixedMasses    masses kept as they are: those the tables already have in Assigned Modifications
	 * @return the mass to write for each site mass
	 */
	static Map<Double, Double> spaceMasses(Map<Double, Integer> psmsBySiteMass, TreeSet<Double> fixedMasses) {
		TreeSet<Double> taken = new TreeSet<>(fixedMasses);
		taken.add(0.0);
		List<Double> byCount = new ArrayList<>(psmsBySiteMass.keySet());
		byCount.sort((a, b) -> psmsBySiteMass.get(a).equals(psmsBySiteMass.get(b)) ? Double.compare(a, b) : psmsBySiteMass.get(b) - psmsBySiteMass.get(a));
		Map<Double, Double> spaced = new HashMap<>();
		for (double mass : byCount) {
			Double below = taken.floor(mass);
			Double above = taken.ceiling(mass);
			Double closest = below == null ? above : above == null ? below : (mass - below <= above - mass ? below : above);
			if (closest != null && Math.abs(closest - mass) < MIN_MASS_SPACING - 1e-9) {
				spaced.put(mass, closest);
			} else {
				taken.add(mass);
				spaced.put(mass, mass);
			}
		}
		return spaced;
	}

	/**
	 * The mass shift to write as a modification for a PSM, or null if its delta mass is no modification.
	 * @param dMass    the PSM's delta mass
	 * @param peakApex apex of the peak its delta mass is in, or null if in none
	 * @param tolDa    precursor tolerance in Da, within which a mass is a zero or isotope error mass
	 * @return the peak apex, or the delta mass if it is in no peak, rounded to the 4 decimals of Assigned Modifications
	 */
	static Float massShift(double dMass, Double peakApex, double tolDa) {
		double mass = peakApex == null ? dMass : peakApex;
		for (int isotope : ISOTOPE_ERRORS) {
			if (Math.abs(mass - isotope * C13_DELTA) <= tolDa)
				return null;
		}
		return (float) (Math.round(mass * 10000) / 10000.0);
	}

	/**
	 * The site to write a PSM's mass shift at: the residue MSFragger localized its delta mass to, the first one if
	 * several tie (as {@link PSM#initializeMods} reads it), or the N-terminus if it localized none.
	 * @param localization the PSM's MSFragger Localization: its peptide, lower case where the delta mass localizes best
	 * @return residue position (1-indexed), or 0 for the N-terminus
	 */
	static int localizedSite(String localization, String peptide) {
		if (localization == null || localization.length() != peptide.length())
			return 0;
		for (int i = 0; i < localization.length(); i++) {
			if (Character.isLowerCase(localization.charAt(i)))
				return i + 1;
		}
		return 0;
	}

	private double toleranceDa(PSM psm) {
		if (precursorUnits == 1)
			return precursorTol * (psm.getBaseCalcPepMass() + psm.getDMass()) / 1e6;
		return precursorTol;
	}

	/**
	 * Whether the PSM's peptide mass plus delta mass is its observed mass, so that moving mass from the delta mass to a
	 * mod keeps the row right. Rows that are not (e.g., where loading moved a disulfide's mass between mods and delta
	 * mass) are left as they are.
	 */
	private static boolean isConsistent(PSMFile table, PSM psm) {
		if (table.precursorCol == -1)
			return true;
		double observed = Double.parseDouble(psm.getColumnValue(table.precursorCol));
		return Math.abs(psm.getBaseCalcPepMass() + psm.getDMass() - observed) <= MAX_MASS_INCONSISTENCY;
	}

	private static void checkColumns(PSMFile table) {
		List<String> missing = new ArrayList<>();
		if (table.dMassCol == -1) missing.add("Delta Mass");
		if (table.assignedModCol == -1) missing.add("Assigned Modifications");
		if (table.modPeptideCol == -1) missing.add("Modified Peptide");
		if (table.peptideCalcMassCol == -1) missing.add("Calculated Peptide Mass");
		if (table.calcMZcol == -1) missing.add("Calculated M/Z");
		if (!missing.isEmpty())
			PTMShepherd.die(String.format("Cannot prepare %s for IonQuant: it has no %s column", table.fname, String.join(", ", missing)));
	}

	private static void writeMassList(Iterable<Double> masses, File massList) {
		try (PrintWriter out = new PrintWriter(massList, StandardCharsets.UTF_8)) {
			for (double mass : masses)
				out.print(String.format(Locale.ROOT, "%.4f", mass) + "\n");
		} catch (IOException e) {
			PTMShepherd.die("Could not write IonQuant mod mass list " + massList + ": " + e.getMessage());
		}
	}
}
