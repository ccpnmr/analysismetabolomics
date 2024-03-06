"""
Module Documentation here

Class to build simulations of 1D 1H NMR spectra in Analysis Metabolomics. Typically returns simulatedSpectrum objects for manipulation. A Simulator can generate a single simulated spectrum or a set of simulations to represent a biological sample.
    Parameters
    ----------
    project : project.
        A ccpn project.
"""
#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
_copyright_ = ""
_credits_ = ""
_licence_ = ("")
_reference_ = ("")
#=========================================================================================
# Last code modification:
#=========================================================================================
_modifiedBy_ = "$modifiedBy: Morgan Hayward $"
_dateModified_ = "$dateModified: 2023-11-24 11:40:40 +0000 (Fri, November, 24, 2023) $"
_version_ = "$Revision: 3.2.0 $"
#=========================================================================================
# Created:
#=========================================================================================
_author_ = "$Author: Morgan Hayward $"
_date_ = "$Date: 2023-11-08 12:37:00 +0000 (Wed, November, 08, 2023) $"
#=========================================================================================
# Start of code
#=========================================================================================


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


class Simulator:
    def __init__(self, project):
        self.project = project

    ######################################################
    # Loading real spectra from unsupported file formats #
    ######################################################
    # Todo move these methods elsewhere, possibly to application?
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
            real = self.project.newHdf5Spectrum(['1H'],
                                                name=f'nmrML_{accession}',
                                                intensities=real_y,
                                                referenceValues=[max(real_x)],
                                                spectralWidthsHz=[(max(real_x) - min(real_x)) * float(500)],
                                                # positions=real_x,
                                                path=path,
                                                pointCounts=[len(real_x)],
                                                spectrometerFrequencies=[float(500)],
                                                autoVersioning=False,
                                                overwrite=True)
            # real.positions = real_x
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
                                   'couplings_Hz'       : pd.DataFrame([[i.get('from_index'), i.get('to_index'), i.get('value')] for i in list(x.find('couplings_Hz'))], columns=['from_index', 'to_index', 'value'])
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
        peaklist_out = [(peak[0] / frequency, peak[1], width, None) for peak in peaklist]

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
        shifts = [float(shift) * frequency for shift in matrix_data['chemical_shifts_ppm'].ppm]
        dimension = len(matrix_data['chemical_shifts_ppm'].index)
        ss_matrix = np.zeros((dimension, dimension))
        for cp_index, line in matrix_data['couplings_Hz'].iterrows():
            j = float(line.value)
            x = int(line.from_index) - 1
            y = int(line.to_index) - 1
            ss_matrix[x, y] = j
        ss_matrix = ss_matrix + ss_matrix.T
        return shifts, ss_matrix

    ########################################
    # Primary methods for external calling #
    ########################################

    def createSimulatedSpectrum(self, name='Simspec', multiplets=None, signals=None, ssm=None, frequency=None, points=65536, limits=None):
        if signals is None:
            signals = peakListFromSpinSystemMatrix(ssm, frequency, 1.0)
        peakList = [(float(peak['chemical_shift']), float(peak['height']), peak['width']) for index, peak in signals.iterrows()]
        x, y = createLineshape(peaklist=peakList,
                               points=points,
                               limits=limits)
        spectrum = self.project.newHdf5Spectrum(['1H'],
                                                name=name,
                                                intensities=y,
                                                referenceValues=[max(x)],
                                                spectralWidthsHz=[(max(x) - min(x)) * float(frequency)],
                                                pointCounts=[len(x)],
                                                spectrometerFrequencies=[frequency],
                                                autoVersioning=False,
                                                overwrite=True)
        spectrum.setSliceData(y)
        simspec = SimulatedSpectrum(spectrum, signals=signals, multiplets=multiplets, ssm=ssm, function='lorentzian')
        return simspec

    # Redundant now
    # def _spectrumFromDatabase(self, simulationData, points, limits, hzwidth):
    #     """Creates a single SimulatedSpectrum object for a given spectrum entry from the database"""
    #     frequency = round(float(simulationData['SpectrumData'].frequency.iloc[0])/10)*10
    #     ppmWidth = hzwidth/frequency
    #     type = simulationData['SpectrumData'].spectrum_type.iloc[0]
    #     if type == 'peak_list':
    #         if simulationData['PeakData'].empty:
    #             peaklist = createPeaklist(peakData=simulationData['PeakOnlyData'], width=ppmWidth)
    #         else:
    #             peaklist = createPeaklist(peakData=simulationData['PeakData'], width=ppmWidth)
    #         multipletIds = set([peak[-1] for peak in peaklist])
    #         multiplets = {}
    #         for id in multipletIds:
    #             shifts = [float(peak[0]) for peak in peaklist if peak[-1] == id]
    #             center = sum(shifts) / len(shifts)
    #             multiplets[id] = {'center': center}
    #         simulatedSpectrum = SimulatedSpectrum(peaklist, multiplets, None, frequency, points, limits)
    #     elif type == 'spin_system':
    #         spinSystemMatrix = createSpinSystemMatrix(simulationData['CouplingData'], simulationData['MultipletData'], frequency)
    #         ssmCenters = [spinSystemMatrix[i][i] for i in range(len(spinSystemMatrix))]
    #         centers = sorted(set(ssmCenters))
    #         multiplets = {}
    #         for i, center in enumerate(centers):
    #             indices = []
    #             for j, ssmCenter in enumerate(ssmCenters):
    #                 if center == ssmCenter:
    #                     indices.append(j)
    #             multiplets[f'{i}'] = {'center': float(center), 'indices': indices, 'scale':1}
    #         peaklist = peakListFromSpinSystemMatrix(spinSystemMatrix, frequency, ppmWidth)
    #         simulatedSpectrum = SimulatedSpectrum(peaklist, multiplets, spinSystemMatrix, frequency, points, limits,)
    #     return simulatedSpectrum

    def spectrumFromFile(self, filePath):
        pass

    def spectrumFromScratch(self, name, frequency, points, limits):
        x, y = createLineshape(peaklist=[],
                               points=points,
                               limits=limits)
        spectrum = self.project.newHdf5Spectrum(['1H'],
                                                name=name,
                                                intensities=y,
                                                referenceValues=[max(x)],
                                                spectralWidthsHz=[(max(x) - min(x)) * float(frequency)],
                                                pointCounts=[len(x)],
                                                spectrometerFrequencies=[frequency],
                                                autoVersioning=False,
                                                overwrite=True)# Set the spectrum slice data and positions to unsure the simulation is the correct shape and size.
        spectrum.setSliceData(y)
        simulatedSpectrum = SimulatedSpectrum(spectrum)
        return simulatedSpectrum

    #########################################
    # Functional methods, called internally #
    #########################################

    # def buildCcpnObjects(self, simulatedSpectrum, metaboliteName='Unknown_Substance', frequency=None, temperature=None,
    #                      pH=None, smiles=None, inChi=None, empiricalFormula=None, molecularMass=None, synonyms=[],
    #                      description=None):
    #     """The final method called to produce the ccpn Analysis spectrum and associated objects"""
    #     name = metaboliteName.replace(' ', '_')
    #
    #     """Create the substance, sample and sample component objects and annotate"""
    #     if pH:
    #         try:
    #             pH = float(pH)
    #         except:
    #             pH = None
    #     sample = self.project.newSample(name=f'database_reference_{name}', pH=pH, ionicStrength=None, amount=None,
    #                                     amountUnit=None, isVirtual=False, isHazardous=None, creationDate=None,
    #                                     batchIdentifier=None, plateIdentifier=None, rowNumber=None,
    #                                     columnNumber=None, comment=None, amountUnits='µL',
    #                                     ionicStrengthUnits='mM')
    #     substances = {substance.name: substance for substance in self.project.substances}
    #     if name in substances:
    #         substance = substances[name]
    #     else:
    #         if molecularMass:
    #             molecularMass = float(molecularMass)
    #         substance = self.project.newSubstance(name=name, labelling='metabolite',
    #                                               substanceType='Molecule', userCode=None, smiles=smiles,
    #                                               inChi=inChi, casNumber=None,
    #                                               empiricalFormula=empiricalFormula,
    #                                               molecularMass=molecularMass,
    #                                               comment=description,
    #                                               synonyms=synonyms, atomCount=0,
    #                                               bondCount=0, ringCount=0, hBondDonorCount=0, hBondAcceptorCount=0,
    #                                               polarSurfaceArea=None, logPartitionCoefficient=None)
    #     sample_component = sample.newSampleComponent(name=name, labelling='metabolite', comment='Something',
    #                                                  role='Compound', concentrationUnit='mol/mol',
    #                                                  concentration=100.0)
    #
    #     spectrum = self.buildCcpnSpectrum(simulatedSpectrum, temperature, frequency, name)
    #     simulatedSpectrum.spectrum = spectrum
    #     substance.referenceSpectra = [spectrum]
    #     sample.spectra = [spectrum]
    #     return spectrum, sample, substance

    def buildCcpnSubstance(self, name='Unknown_Substance', smiles=None, inChi=None, empiricalFormula=None,
                           molecularMass=None, synonyms=[], description=None, spectrum=None):
        """The final method called to produce the ccpn Analysis spectrum and associated objects"""
        name = name.replace(' ', '_')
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

        return substance

    def buildCcpnSample(self, name, pH=None, concentration=0, concentrationUnit='mol/mol'):
        try:
            pH = float(pH)
        except:
            pH = None
        sample = self.project.newSample(name=name, pH=pH, ionicStrength=None, amount=None,
                                        amountUnit=None, isVirtual=False, isHazardous=None, creationDate=None,
                                        batchIdentifier=None, plateIdentifier=None, rowNumber=None,
                                        columnNumber=None, comment=None, amountUnits='µL',
                                        ionicStrengthUnits='mM')
        sampleComponent = sample.newSampleComponent(name=name, labelling='metabolite', comment='Something',
                                                    role='Compound', concentrationUnit=concentrationUnit,
                                                    concentration=concentration)
        return sample, sampleComponent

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
                                                 temperature=temperature, pointsCount=[len(y)])
        # spectrum.setSliceData(y)
        return spectrum

    def generateMixtureSpectrum(self, fileDataList, frequency=None, linewidth=1, points=65536, limits=(12, -1), noise=None, randomiseConcentration=False):
        pass

    # def mixture_spectrum(self, metabolites=None, frequency=None, width=0.004, createCcpnSpectrum=True,
    #                      points=65536, limits=None, global_shift=0, randomConcnetration=False, function='lorentzian', plotting='peaklist', output='spectrum'):
    #     """
    #     Creates a single spectrum containing a mixture of metabolites
    #     """
    #     if not metabolites:
    #         targets = ['SU:1', 'SU:2', 'SU:9', 'SU:70', 'SU:1', 'SU:72', 'SU:102', 'SU:119', 'SU:120', 'SU:138',
    #                    'SU:149', 'SU:185', 'SU:215', 'SU:230', 'SU:234', 'SU:246', 'SU:320', 'SU:364', 'SU:365',
    #                    'SU:426', 'SU:468', 'SU:475', 'SU:279', 'SU:405', 'SU:506', 'SU:456']
    #     total_peaks = []
    #     concentrations = []
    #     for target in targets:
    #         if target.startswith('SU'):
    #             metabolite_id = target
    #             name = None
    #         else:
    #             name = target
    #             metabolite_id = None
    #         if randomConcnetration is True:
    #             concentration = random.randint(0, 100) / 100
    #             concentrations.append(concentration)
    #         else:
    #             concentration = 1
    #
    #         metabolite_data = self.caller.get_metabolite_data(metabolite_id=metabolite_id, name=name, field=None)
    #         for metaboliteIndex, metabolite in metabolite_data.iterrows():
    #             if plotting == 'spin_system':
    #                 sample_id = metabolite.sample_id
    #                 spectrum_data = self.caller.get_spectrum_data(sample_id)
    #                 for spectrumIndex, spectrum_line in spectrum_data.iterrows():
    #                     splitting_data, multiplet_data = self.caller.get_splitting_data(spectrum_line.spectrum_id)
    #                     spinSystemMatrix = createSpinSystemMatrix(splitting_data, multiplet_data, frequency)
    #                     peaklist = peakListFromSpinSystemMatrix(spinSystemMatrix, frequency, width)
    #                     if concentration != 1:
    #                         peaklist = [(peak[0], peak[1] * concentration, peak[2], peak[3]) for peak in peaklist]
    #                     total_peaks += peaklist
    #     if output == 'peaklist':
    #         return total_peaks
    #     else:
    #         x, y = createLineshape(total_peaks, points, limits)
    #     if output == 'lineshape':
    #         return x, y, concentrations
    #     elif output == 'spectrum_object':
    #         spectrum = self.project.newEmptySpectrum(['1H'], name=f'Mixture_{round(frequency)}',
    #                                                  intensities=y,
    #                                                  positions=x, spectrometerFrequencies=[frequency])
    #         spectrum.setSliceData(y)
    #         return spectrum

    def generateMixtureDataset(self):
        """Creates multiple spectra with the same mixture with different conditions"""
        pass


def createPeaklist(peakData, scale_factor=1, width=None, shift=0):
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
        peaklist.append((float(line['shift']) + shift, float(line['intensity']) / scale_factor, peakwidth, multiplet_id))
    return peaklist
