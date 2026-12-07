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
import java.util.LinkedHashSet;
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
 *     first of tied best sites), or at the N-terminus if it was not localized, if that site is free: it has no mod, and
 *     is not a site that can carry a label (ionquant_prep_label_sites: the N-terminus and K for TMT, K and R for SILAC).
 *     Otherwise it goes to the next free site, toward the C-terminus and then back toward the N-terminus
 *     ({@link #placementSite}), and a PSM with no free site is left as it was. A shift is never summed with a mod (one
 *     mass per site in Assigned Modifications): a TMT label's N-term(229.1629) would no longer be found by its mass, so
 *     TMT-Integrator would take the PSM for unlabeled. Label sites are skipped whether or not they have a label, so all
 *     label states of a peptide take a shift at one site, and IonQuant still pairs its light and heavy forms.</li>
 *     <li>a shift that is the loss of a mod the PSM has (e.g. -15.9949 on a peptide with an oxidized M) removes that
 *     mod instead: the PSM is of the peptide without it</li>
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
		/* of the PSMs with a mass shift: those whose shift went to another free site, as the site its localization gives
		 * (or the N-terminus) has a mod or can carry a label; and those whose shift removed a mod it is the loss of */
		public int movedToFreeSite, cancelledMod;
		/* PSMs left as they were, as no site of their peptide is free to take their shift */
		public int noFreeSite;
	}

	/** The PSMs of one ion as written: the same peptide, mods, mass shift and site. They are written alike. */
	private static class Ion {
		final double massShift;    // the shift before spacing, to 4 decimals
		final int site;
		final Float cancelledMod;  // the mass of the mod at the site that the shift is the loss of, or null if it had none
		int psmCount = 0;
		float writtenShift;        // the mass written at the site: moved from the delta mass into the peptide mass

		Ion(float massShift, int site, Float cancelledMod) {
			this.massShift = PSM.round4(massShift);
			this.site = site;
			this.cancelledMod = cancelledMod;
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
				int site = placementSite(localization, psm.getPeptide(), psm.getAssignedMods(), massShift, cancelTolerance(psm));
				if (site == -1) {
					summary.noFreeSite++;
					continue;
				}
				Float cancelledMod = modMassAt(psm.getAssignedMods(), site);
				if (cancelledMod != null)
					summary.cancelledMod++;
				else if (site != preferredSite(localization, psm.getPeptide()))
					summary.movedToFreeSite++;
				if (peak == -1)
					summary.outsidePeaks++;
				else
					summary.inPeak++;
				Ion ion = ions.computeIfAbsent(psm.getPeptide() + "|" + psm.printAssignedMods() + "|" + massShift + "|" + site,
						k -> new Ion(massShift, site, cancelledMod));
				ion.psmCount++;
				tableIons[i] = ion;
			}
			psmIons.put(table, tableIons);
		}

		/* The masses written, spaced from each other. A shift that cancels a mod out writes no mass: it is the mod's
		 * mass taken off, which leaves the site with none, and the residual delta mass keeps the rest. */
		Map<Double, Integer> psmsByShift = new HashMap<>();
		for (Ion ion : ions.values()) {
			if (ion.cancelledMod == null)
				psmsByShift.merge(ion.massShift, ion.psmCount, Integer::sum);
		}
		Map<Double, Double> spacedMasses = spaceMasses(psmsByShift, tableModMasses);
		TreeSet<Double> massesWritten = new TreeSet<>();
		for (Ion ion : ions.values()) {
			if (ion.cancelledMod != null) {
				ion.writtenShift = PSM.roundTo4Decimals(-PSM.round4(ion.cancelledMod));
				continue;
			}
			double shift = spacedMasses.get(ion.massShift);
			if (shift != ion.massShift)
				summary.snapped += ion.psmCount;
			ion.writtenShift = PSM.roundTo4Decimals(shift);
			if (Math.abs(shift) >= 0.0005)
				massesWritten.add(shift);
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
					psm.writeForQuant(ion.site, ion.writtenShift, table.dMassCol, table.peptideCalcMassCol, table.calcMZcol, table.assignedModCol, table.modPeptideCol);
					shiftStrs.add(psm.siteLabel(ion.site) + String.format(Locale.ROOT, "(%.4f)", ion.writtenShift));
				} else if (isConsistent(table, psm)) {
					psm.writeForQuant(0, null, table.dMassCol, table.peptideCalcMassCol, table.calcMZcol, table.assignedModCol, table.modPeptideCol);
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
	 * The mass to write for each mass shift, so that the masses written are at least {@link #MIN_MASS_SPACING} apart.
	 * Masses are taken in order of how many PSMs have them (then by mass), and one too close to a mass taken before,
	 * or to a mass the tables already have, is written as that mass. One too close to 0 is written as 0: no mod, rather
	 * than a mod of a few mDa.
	 * @param psmsByMass  mass shifts, with how many PSMs have each
	 * @param fixedMasses masses kept as they are: those the tables already have in Assigned Modifications
	 * @return the mass to write for each mass shift
	 */
	static Map<Double, Double> spaceMasses(Map<Double, Integer> psmsByMass, TreeSet<Double> fixedMasses) {
		TreeSet<Double> taken = new TreeSet<>(fixedMasses);
		taken.add(0.0);
		List<Double> byCount = new ArrayList<>(psmsByMass.keySet());
		byCount.sort((a, b) -> psmsByMass.get(a).equals(psmsByMass.get(b)) ? Double.compare(a, b) : psmsByMass.get(b) - psmsByMass.get(a));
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
	 * The site to write a PSM's mass shift at, taking the PSM's sites in the order of {@link #candidateSites}:
	 * <ol>
	 *     <li>the first with a mod the shift is the loss of (the two sum to within {@code cancelTol} of 0): the shift
	 *     removes that mod, so the PSM is written as the peptide without it, not with a mod and its own loss</li>
	 *     <li>otherwise the first free site: one with no mod, which is not a label site ({@link #isLabelSite}). A shift
	 *     is never summed with a mod (Assigned Modifications holds one mass per site), as e.g. a TMT label's
	 *     N-term(229.1629) would become N-term(245.1578), which downstream tools cannot read as a label plus a shift.
	 *     A label site is skipped whether or not it has a label, so all label states of a peptide (light and heavy)
	 *     get a shift at one site.</li>
	 * </ol>
	 * @param localization the PSM's MSFragger Localization: its peptide, lower case where the delta mass localizes best
	 * @param mods         the PSM's mods
	 * @param shift        the mass shift to write, to 4 decimals
	 * @param cancelTol    how close to 0 a mod's mass plus the shift is for the shift to be the loss of that mod
	 * @return 0 for the N-terminus, residue position (1-indexed), peptide length + 1 for the C-terminus, or -1 if no
	 * site is free (and no mod is cancelled)
	 */
	int placementSite(String localization, String peptide, List<Mod> mods, double shift, double cancelTol) {
		List<Integer> sites = candidateSites(localization, peptide);
		for (int site : sites) {
			Float modMass = modMassAt(mods, site);
			if (modMass != null && Math.abs(PSM.round4(modMass) + shift) <= cancelTol)
				return site;
		}
		for (int site : sites) {
			if (modMassAt(mods, site) == null && !isLabelSite(peptide, site))
				return site;
		}
		return -1;
	}

	/**
	 * Every site of a peptide, in the order a PSM's mass shift is placed:
	 * <ol>
	 *     <li>the residues MSFragger localized the PSM's delta mass to, in order (one, or several that tie), or the
	 *     N-terminus if it localized none ({@link #preferredSite} is the first of these)</li>
	 *     <li>the sites after the first of those, through the C-terminus</li>
	 *     <li>the sites before it, back to the N-terminus: a shift localized near the C-terminus stays near it rather
	 *     than going round to the N-terminus</li>
	 * </ol>
	 * @return 0 for the N-terminus, residue positions (1-indexed), peptide length + 1 for the C-terminus
	 */
	static List<Integer> candidateSites(String localization, String peptide) {
		List<Integer> localized = localizedSites(localization, peptide);
		int start = localized.isEmpty() ? 0 : localized.get(0);
		LinkedHashSet<Integer> sites = new LinkedHashSet<>(localized);
		sites.add(start);
		for (int site = start + 1; site <= peptide.length() + 1; site++)
			sites.add(site);
		for (int site = start - 1; site >= 0; site--)
			sites.add(site);
		return new ArrayList<>(sites);
	}

	/** The mass of the mod at a site, or null if it has none */
	static Float modMassAt(List<Mod> mods, int site) {
		for (Mod mod : mods) {
			if (mod.position == site)
				return mod.mass;
		}
		return null;
	}

	/**
	 * How close to 0 a mod's mass plus a PSM's mass shift is for the shift to be the loss of that mod: the precursor
	 * tolerance, within which the PSM's precursor is of the peptide without it (as for the zero peak), and at least
	 * {@link #MIN_MASS_SPACING}, as a mass closer to 0 than that is written as none ({@link #spaceMasses})
	 */
	private double cancelTolerance(PSM psm) {
		return Math.max(toleranceDa(psm), MIN_MASS_SPACING);
	}

	/**
	 * The site a PSM's mass shift goes to if it is free: the residue MSFragger localized its delta mass to, the first
	 * one if several tie (as {@link PSM#initializeMods} reads it), or the N-terminus if it localized none
	 * @return residue position (1-indexed), or 0 for the N-terminus
	 */
	static int preferredSite(String localization, String peptide) {
		List<Integer> localized = localizedSites(localization, peptide);
		return localized.isEmpty() ? 0 : localized.get(0);
	}

	/**
	 * The residues MSFragger localized a PSM's delta mass to: those lower case in its MSFragger Localization (several
	 * if they tie), or none if it localized none or the localization is not of this peptide
	 * @return residue positions (1-indexed), in order
	 */
	static List<Integer> localizedSites(String localization, String peptide) {
		List<Integer> sites = new ArrayList<>();
		if (localization == null || localization.length() != peptide.length())
			return sites;
		for (int i = 0; i < localization.length(); i++) {
			if (Character.isLowerCase(localization.charAt(i)))
				sites.add(i + 1);
		}
		return sites;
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
