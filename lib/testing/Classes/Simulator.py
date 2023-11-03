from ccpn.AnalysisMetabolomics.lib.testing.Classes.SimulatedSpectrum import SimulatedSpectrum
from ccpn.AnalysisMetabolomics.lib.testing.Functions.LineshapeCreator import createLineshape
from ccpn.AnalysisMetabolomics.lib.testing.Functions.SpinSystemMatrixCreator import createSpinSystemMatrix, peakListFromSpinSystemMatrix
import numpy as np
import numbers
import random
import math
import xml.etree.ElementTree as et
import base64
from pathlib import Path
from scipy import spatial
import pandas as pd
from nmrsim import plt, qm

"""
Class to build the ccpn objects and simulated spectrum objects.
"""


class Simulator:
    def __init__(self, project):
        self.project = project

    def spectrum_from_nmrML(self, filepath, output='spectrum_object', path=None):
        """Creates a simulated spectrum from an nmrML file only with lineshape"""
        filepath = Path(filepath)
        file = filepath.name
        accession = file.split('_')[0]
        tree = et.parse(filepath)
        root = tree.getroot()
        root_tag = root.tag.rstrip('nmrML')
        base64_spectrum_array = next(root.iter(f'{root_tag}spectrumDataArray')).text

        spectrum_array_bytes = base64.b64decode(base64_spectrum_array)
        translated_array = np.frombuffer(spectrum_array_bytes, dtype=np.float64)
        real_y = translated_array[1::2]
        real_x = translated_array[0::2]
        if output == 'spectrum_object':
            real = self.project.newHdf5Spectrum(['1H'], name=f'nmrML_{accession}', intensities=real_y, positions=real_x,
                                                path=path, pointCounts=[len(real_y)])
            real.positions = real_x
            real.setSliceData(real_y)
            return real
        elif output == 'lineshape':
            return real_x, real_y
        else:
            print('Please choose either "spectrum_object" or "lineshape" for output argument')

    def spectrum_from_spin_system_matrix_xml(self, filepath, width=0.004, frequency=None, points=65536, limits=None, output='spectrum_object', priority='sub'):
        """Creates a simulated spectrum from the spin system matrix in a GISSMO xml file.
        Uses the qm module from nmrsim to generate the spectra.
        Prioritises sub-matrices to reduce memory usage"""
        # Gather the spin system matrix and the assignment
        tree = et.parse(filepath)
        root = tree.getroot()
        coupling_matrices = {
            x.find('label').text: {'chemical_shifts_ppm': pd.DataFrame([[i.get('index'), i.get('ppm')] for i in list(x.find('chemical_shifts_ppm'))], columns=['index', 'ppm']).set_index('index'),
                                   'couplings_Hz': pd.DataFrame([[i.get('from_index'), i.get('to_index'), i.get('value')] for i in list(x.find('couplings_Hz'))], columns=['from_index', 'to_index', 'value'])
                                   } for x in root.findall('coupling_matrix')
        }

        # Get the standard frequency if not given as an argument
        if frequency is None:
            frequency = float(next(root.iter('field_strength')).text)
        name = next(root.iter('name')).text

        # Create the peaklist from the spin system matrix or divided matrix
        peaklist = []
        if len(coupling_matrices) > 1 and priority == 'sub':
            for matrix in coupling_matrices:
                if matrix != 'merged':
                    shifts, ss_matrix = self.make_ss_matrix(coupling_matrices[matrix], frequency)
                    if len(ss_matrix) > 11:
                        print('spin system matrix is too large')
                        break
                    if len(ss_matrix) == 0:
                        continue
                    peaklist += qm.qm_spinsystem(shifts, ss_matrix)
        else:
            shifts, ss_matrix = self.make_ss_matrix(coupling_matrices[list(coupling_matrices)[0]], frequency)
            if len(ss_matrix) < 12:
                peaklist += qm.qm_spinsystem(shifts, ss_matrix)
            else:
                print('spin system matrix is too large')
        if len(peaklist) == 0:
            # todo sort out outputs so that this method can work if spin system matrices are too large
            return None, None
        peaklist_out = [(peak[0]/frequency, peak[1], width, None) for peak in peaklist]

        # Manage outputs
        if output == 'peaklist':
            return peaklist_out
        else:
            x, y = createLineshape(peaklist_out, points, limits)
        if output == 'lineshape':
            return x, y
        elif output == 'spectrum_object':
            spectrum = self.project.newEmptySpectrum(['1H'], name=f'GISSMO_{name.replace(" ", "_")}_{round(frequency)}', intensities=y,
                                                     positions=x, spectrometerFrequencies=[frequency])
            spectrum.setSliceData(y)
            return spectrum

    def make_ss_matrix(self, matrix_data, frequency):
        """Builds a spin system matrix from dataframes of chemical shift and coupling data"""
        shifts = [float(shift)*frequency for shift in matrix_data['chemical_shifts_ppm'].ppm]
        dimension = len(matrix_data['chemical_shifts_ppm'].index)
        ss_matrix = np.zeros((dimension, dimension))
        for cp_index, line in matrix_data['couplings_Hz'].iterrows():
            j = float(line.value)
            x = int(line.from_index)-1
            y = int(line.to_index)-1
            ss_matrix[x, y] = j
        ss_matrix = ss_matrix + ss_matrix.T
        return shifts, ss_matrix

    def spectrumFromDatabase(self, simulationData, points, limits, hzwidth):
        """Creates a single SimulatedSpectrum object for a given spectrum entry from the database"""
        frequency = round(float(simulationData['SpectrumData'].frequency.iloc[0])/10)*10
        ppmWidth = hzwidth/frequency
        type = simulationData['SpectrumData'].spectrum_type.iloc[0]
        if type == 'peak_list':
            if simulationData['PeakData'].empty:
                peaklist = self.create_peaklist(peakData=simulationData['PeakOnlyData'], width=ppmWidth)
            else:
                peaklist = self.create_peaklist(peakData=simulationData['PeakData'], width=ppmWidth)
            multipletIds = set([peak[-1] for peak in peaklist])
            multiplets = {}
            for id in multipletIds:
                shifts = [float(peak[0]) for peak in peaklist if peak[-1] == id]
                center = sum(shifts) / len(shifts)
                multiplets[id] = {'center': center}
            simulatedSpectrum = SimulatedSpectrum(peaklist, multiplets, None, frequency, points, limits)
        elif type == 'spin_system':
            spinSystemMatrix = createSpinSystemMatrix(simulationData['CouplingData'], simulationData['MultipletData'], frequency)
            ssmCenters = [spinSystemMatrix[i][i] for i in range(len(spinSystemMatrix))]
            centers = sorted(set(ssmCenters))
            multiplets = {}
            for i, center in enumerate(centers):
                indices = []
                for j, ssmCenter in enumerate(ssmCenters):
                    if center == ssmCenter:
                        indices.append(j)
                multiplets[f'{i}'] = {'center': float(center), 'indices': indices, 'scale':1}
            peaklist = peakListFromSpinSystemMatrix(spinSystemMatrix, frequency, ppmWidth)
            simulatedSpectrum = SimulatedSpectrum(peaklist, multiplets, spinSystemMatrix, frequency, points, limits,)
        return simulatedSpectrum

    def spectrumFromFile(self, filePath):
        pass

    def spectrumFromScratch(self, frequency, points, limits):
        simulatedSpectrum = SimulatedSpectrum(frequency=frequency, points=points, limits=limits)
        return simulatedSpectrum

    def buildCcpnObjects(self, simulatedSpectrum, metaboliteName='Unknown_Substance', frequency=None, temperature=None,
                         pH=None, smiles=None, inChi=None, empiricalFormula=None, molecularMass=None, synonyms=[],
                         description=None):
        """The final method called to produce the ccpn Analysis spectrum and associated objects"""
        name = metaboliteName.replace(' ', '_')

        """Create the substance, sample and sample component objects and annotate"""
        if pH:
            try:
                pH = float(pH)
            except:
                pH = None
        sample = self.project.newSample(name=f'database_reference_{name}', pH=pH, ionicStrength=None, amount=None,
                                        amountUnit=None, isVirtual=False, isHazardous=None, creationDate=None,
                                        batchIdentifier=None, plateIdentifier=None, rowNumber=None,
                                        columnNumber=None, comment=None, amountUnits='µL',
                                        ionicStrengthUnits='mM')
        substances = {substance.name: substance for substance in self.project.substances}
        if name in substances:
            substance = substances[name]
        else:
            if molecularMass:
                molecularMass = float(molecularMass)
            substance = self.project.newSubstance(name=name, labelling='metabolite',
                                                  substanceType='Molecule', userCode=None, smiles=smiles,
                                                  inChi=inChi, casNumber=None,
                                                  empiricalFormula=empiricalFormula,
                                                  molecularMass=molecularMass,
                                                  comment=description,
                                                  synonyms=synonyms, atomCount=0,
                                                  bondCount=0, ringCount=0, hBondDonorCount=0, hBondAcceptorCount=0,
                                                  polarSurfaceArea=None, logPartitionCoefficient=None)
        sample_component = sample.newSampleComponent(name=name, labelling='metabolite', comment='Something',
                                                     role='Compound', concentrationUnit='mol/mol',
                                                     concentration=100.0)

        spectrum = self.buildCcpnSpectrum(simulatedSpectrum, temperature, frequency, name)
        simulatedSpectrum.spectrum = spectrum
        substance.referenceSpectra = [spectrum]
        sample.spectra = [spectrum]
        return spectrum, sample, substance

    def buildCcpnSpectrum(self, simulatedSpectrum, temperature, frequency, name):
        """Create the spectrum object and assign it to the sample and substance objects"""
        x, y = createLineshape(simulatedSpectrum.peakList, simulatedSpectrum.points, simulatedSpectrum.limits,
                               simulatedSpectrum.function)
        if temperature:
            temperature = float(temperature)
        if frequency:
            frequency = float(frequency)
        spectrum = self.project.newEmptySpectrum(['1H'], name=f'db_ref_{name}',
                                                 intensities=y, positions=x, spectrometerFrequencies=[frequency],
                                                 temperature=temperature)
        spectrum.setSliceData(y)
        return spectrum

    def mixture_spectrum(self, metabolites=None, frequency=None, width=0.004, createCcpnSpectrum=True,
                      points=65536, limits=None, global_shift=0, randomConcnetration=False, function='lorentzian', plotting='peaklist', output='spectrum'):
        """
        Creates a single spectrum containing a mixture of metabolites
        """
        if not metabolites:
            targets = ['SU:1', 'SU:2', 'SU:9', 'SU:70', 'SU:1', 'SU:72', 'SU:102', 'SU:119', 'SU:120', 'SU:138',
                           'SU:149', 'SU:185', 'SU:215', 'SU:230', 'SU:234', 'SU:246', 'SU:320', 'SU:364', 'SU:365',
                           'SU:426', 'SU:468', 'SU:475', 'SU:279', 'SU:405', 'SU:506', 'SU:456']
        total_peaks = []
        concentrations = []
        for target in targets:
            if target.startswith('SU'):
                metabolite_id = target
                name = None
            else:
                name = target
                metabolite_id = None
            if randomConcnetration is True:
                concentration = random.randint(0, 100)/100
                concentrations.append(concentration)
            else:
                concentration = 1

            metabolite_data = self.caller.get_metabolite_data(metabolite_id=metabolite_id, name=name, field=None)
            for metaboliteIndex, metabolite in metabolite_data.iterrows():
                if plotting == 'spin_system':
                    sample_id = metabolite.sample_id
                    spectrum_data = self.caller.get_spectrum_data(sample_id)
                    for spectrumIndex, spectrum_line in spectrum_data.iterrows():
                        splitting_data, multiplet_data = self.caller.get_splitting_data(spectrum_line.spectrum_id)
                        spinSystemMatrix = createSpinSystemMatrix(splitting_data, multiplet_data, frequency)
                        peaklist = peakListFromSpinSystemMatrix(spinSystemMatrix, frequency, width)
                        if concentration != 1:
                            peaklist = [(peak[0], peak[1]*concentration, peak[2], peak[3]) for peak in peaklist]
                        total_peaks += peaklist
        if output == 'peaklist':
            return total_peaks
        else:
            x, y = createLineshape(total_peaks, points, limits)
        if output == 'lineshape':
            return x, y, concentrations
        elif output == 'spectrum_object':
            spectrum = self.project.newEmptySpectrum(['1H'], name=f'Mixture_{round(frequency)}',
                                                     intensities=y,
                                                     positions=x, spectrometerFrequencies=[frequency])
            spectrum.setSliceData(y)
            return spectrum


    def spectra_dataset(self):
        """Creates multiple spectra with the same mixture with different conditions"""
        pass

    def scale_peaks_by_field(self, spectrum_data, target_field):
        """Scales the peak position to match multiplet shape to the target field.
        Takes the pandas dataframe from the database caller.
        Returns a changed spectrum_data pandas dataframe."""
        current_field = float(spectrum_data['frequency'][0])
        scale = target_field / current_field
        for multiplet_id in set(spectrum_data.multiplet_id):
            center = float(spectrum_data.loc[spectrum_data['multiplet_id'] == multiplet_id, 'center'].values[0])
            multiplet_pos_hz = center * current_field
            new_pos = multiplet_pos_hz * scale
            multiplet_diff = new_pos - multiplet_pos_hz
            for index, peak in spectrum_data[spectrum_data.multiplet_id == multiplet_id].iterrows():
                new_pos = ((float(peak['shift']) * current_field) + multiplet_diff) / target_field
                spectrum_data.at[index, 'shift'] = new_pos
        spectrum_data.loc[:, 'frequency'] = target_field
        return spectrum_data

    def create_peaklist(self, peakData, scale_factor=1, width=None, shift=0):
        """Creates a list peaks for the lineshape creator.
        Requires the spectral data in pandas dataframe.
        Returns a list of tuples containing (position, height, width) for each peak."""
        peaklist = []
        multiplet_id = None
        for index, line in peakData.iterrows():
            if line['multiplet_id'] != multiplet_id:
                multiplet_id = line['multiplet_id']
            if not width:
                peakwidth = float(line['width'])
            else:
                peakwidth = width
            peaklist.append((float(line['shift'])+shift, float(line['intensity']) / scale_factor, peakwidth, multiplet_id))
        return peaklist

    def generate_multiplet(self, spectrum, position, protons, splitting, width):
        """Adds a multiplet to a ccpn analysis spectrum object
        The splitting variable is a list of tuples containing (j-coupling, number of protons causing splitting)"""
        splitting_scaled = [(split[0] / spectrum.spectrometerFrequencies[0], split[1]) for split in splitting]
        peaklist = multiplet((position, protons), splitting_scaled)
        peaklist_ww = [(peak[0], peak[1], width) for peak in peaklist]
        pl = spectrum.peakLists[-1]
        peak_object_list = [pl.newPeak(position=[peak[0]], height=peak[1], lineWidths=(peak[2],)) for peak in
                            peaklist_ww]
        if len(spectrum.multipletLists) == 0:
            ml = spectrum.newMultipletList()
        else:
            ml = spectrum.multipletLists[-1]
        ml.newMultiplet(peaks=peak_object_list)
        self.set_spectrum_lineshape(spectrum)

    def optimise_peak_match(self, peak, ref_spectrum):
        """Automatically optimises simulated peak height against a reference spectrum"""
        spectrum = peak.spectrum
        match_value = 1 - spatial.distance.cosine(spectrum.intensities, ref_spectrum.intensities)
        print(f'initial match score: {match_value}')
        initial_height = peak.height
        height_change = peak.height / 10
        while height_change > initial_height / 1000:
            peak.height += height_change
            self.set_spectrum_lineshape(spectrum)
            new_match_value = 1 - spatial.distance.cosine(spectrum.intensities, ref_spectrum.intensities)
            print(f'new score by adding: {new_match_value}')
            if new_match_value >= match_value:
                print(f'match improved to {new_match_value} by adding {height_change} to peak height')
                match_value = new_match_value
                continue
            else:
                peak.height -= (height_change * 2)
                self.set_spectrum_lineshape(spectrum)
                new_match_value = 1 - spatial.distance.cosine(spectrum.intensities, ref_spectrum.intensities)
                print(f'new score by removing: {new_match_value}')
                if new_match_value >= match_value:
                    print(f'match improved to {new_match_value} by subtracting {height_change} from peak height')
                    match_value = new_match_value
                    continue
                else:
                    height_change = height_change / 2

    def optimise_height_crude(self, peak, ref_spectrum):
        spectrum = peak.spectrum
        match_score = 1 - spatial.distance.cosine(spectrum.intensities, ref_spectrum.intensities)
        line_height = spectrum.intensities[(np.abs(spectrum.positions - peak.position[0])).argmin()]
        diff = line_height - peak.height
        while diff > line_height / 1000:
            peak.height += (diff / 2)
            points = len(spectrum.intensities)
            limits = (max(spectrum.positions), min(spectrum.positions))
            peaklist = self.create_peaklist_from_spectrum_object(spectrum)
            x, y = createLineshape(peaklist, points=points, limits=limits)
            new_match_score = 1 - spatial.distance.cosine(y, ref_spectrum.intensities)
            if new_match_score > match_score:
                match_score = new_match_score
                spectrum.intensities = y
                self.set_spectrum_lineshape(spectrum)
            else:
                break

    def scale_by_frequency(self, spectrum, frequency_target):
        """Changes the shape of all multiplets in the spectrum based on field strength.
        Essentially returns the spectrum to the hz scale, moves the multiplets and associated peaks, then returns to ppm
        by new value"""
        current_frequency = spectrum.spectrometerFrequencies[0]
        scale = frequency_target / current_frequency
        for multiplet in spectrum.multiplets:
            multiplet_pos_hz = multiplet.position[0] * current_frequency
            new_pos = multiplet_pos_hz * scale
            multiplet_diff = new_pos - multiplet_pos_hz
            for peak in multiplet.peaks:
                new_pos = ((peak.position[0] * current_frequency) + multiplet_diff) / frequency_target
                peak.position = (new_pos,)
        spectrum.spectrometerFrequencies = [frequency_target]
        # following line may be changed in the hard code to allow automatic changing of spectrometerFrequencies
        spectrum._setDimensionalAttributes('_valuePerPoint', [vpp * frequency_target / freq for vpp, freq in
                                                              zip(spectrum._valuePerPoints,
                                                                  spectrum.spectrometerFrequencies)])
        self.set_spectrum_lineshape(spectrum)


def multiplet(signal, couplings, tolerance=0.0):
    """
    Splits a set of signals into first-order multiplets.

    Parameters
    ---------
    signal : (float, float)
        a (frequency (Hz), intensity) tuple;
    couplings : [(float, int)...]
        A list of (*J*, # of nuclei) tuples. The order of the tuples in
        couplings does not matter.
        e.g. to split a signal into a *dt, J* = 8, 5 Hz, use:
        ``couplings = [(8, 2), (5, 3)]``
    tolerance : float
        a value for merging peaks that are close enough in chemical shift to be observed as one

    Returns
    -------
    [(float, float)...]
        a sorted peaklist for the multiplet that results from splitting the
        signal by each J.
    """
    res = [signal]
    for coupling in couplings:
        for i in range(coupling[1]):
            res = _doublet(res, coupling[0])
    return sorted(reduce_peaks(res, tolerance))


def _doublet(plist, J):
    """
    Applies a *J* coupling to each signal in a list of (frequency, intensity)
    signals, creating two half-intensity signals at +/- *J*/2.

    Parameters
    ---------
    plist : [(float, float)...]
        a list of (frequency{Hz}, intensity) tuples.
    J : float
        The coupling constant in Hz.

    Returns
    -------
    [(float, float)...]
        a list of (frequency, intensity) tuples.
    """
    res = []
    for v, i in plist:
        res.append((v - J / 2, i / 2))
        res.append((v + J / 2, i / 2))
    return res


def reduce_peaks(plist_, tolerance=0):
    """
    Takes a list of (x, y) tuples and adds together tuples whose values are
    within a certain tolerance limit.

    Parameters
    ---------
    plist_ : [(float, float)...]
        A list of (x, y) tuples
    tolerance : float
        tuples that differ in x by <= tolerance are combined using `add_peaks`

    Returns
    -------
    [(float, float)...]
        a list of (x, y) tuples where all x values differ by > `tolerance`
    """
    res = []
    work = []  # an accumulator of peaks to be added
    plist = sorted(plist_)
    for peak in plist:
        if not work:
            work.append(peak)
            continue
        if peak[0] - work[-1][0] <= tolerance:
            work.append(peak)
            continue
        else:
            res.append(add_peaks(work))
            work = [peak]
    if work:  # process any remaining work after for loop
        res.append(add_peaks(work))

    return res


def add_peaks(plist):
    """
    Reduces a list of (frequency, intensity) tuples to an
    (average frequency, total intensity) tuple.

    Parameters
    ----------
    plist: [(float, float)...]
        a list of (frequency, intensity) tuples

    Returns
    -------
    (float, float)
        a tuple of (average frequency, total intensity)
    """
    v_total = 0
    i_total = 0
    for v, i in plist:
        v_total += v
        i_total += i
    return v_total / len(plist), i_total
