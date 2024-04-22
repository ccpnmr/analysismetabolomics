"""
Module Documentation here

Home for a handful of useful spin system matrix related functions.
Spin system matrices are awkward to handle and can be confusing for users.
These functions make working with spin system matrices easier.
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
_dateModified_ = "$dateModified: 2023-11-24 11:42:59 +0000 (Fri, November, 24, 2023) $"
_version_ = "$Revision: 3.2.0 $"
#=========================================================================================
# Created:
#=========================================================================================
_author_ = "$Author: Morgan Hayward $"
_date_ = "$Date: 2023-11-15 10:46:00 +0000 (Wed, November, 15, 2023) $"
#=========================================================================================
# Start of code
#=========================================================================================


# from nmrsim import qm
from nmrsim.qm import hamiltonian_sparse, _intensity_and_energy, hamiltonian_dense, _transition_matrix_dense, qm_spinsystem, _tm_cache, normalize_peaklist
import numpy as np
import pandas as pd
import os
import sys


def createSpinSystemMatrix(splitting_data, multiplet_data, frequency):
    shifts = [float(shift) * frequency for shift in multiplet_data.center]
    dimension = len(multiplet_data.index)
    ss_matrix = np.zeros((dimension, dimension))
    for cp_index, line in splitting_data.iterrows():
        j = float(line.j)
        x = int(line.multiplet_id1.split('.')[-1]) - 1
        y = int(line.multiplet_id2.split('.')[-1]) - 1
        # x = multiplet_data.index[multiplet_data['multiplet_id'] == line.multiplet_id1].tolist()[0]
        # y = multiplet_data.index[multiplet_data['multiplet_id'] == line.multiplet_id2].tolist()[0]
        ss_matrix[x, y] = j
    ss_matrix = ss_matrix + ss_matrix.T
    # if len(ss_matrix) > 11:
    #     print('spin system matrix is too large')
    #     return None
    for index, shift in enumerate(shifts):
        ss_matrix[index][index] = round(shift / frequency, 4)
    return ss_matrix


def peakListFromSpinSystemMatrix(spinSystemMatrix, frequency, width):
    breaks = [index + 1 for index in range(len(spinSystemMatrix) - 1) if not np.any(spinSystemMatrix[:index + 1, index + 1:] != 0)]
    breaks = [0] + breaks + [len(spinSystemMatrix)]
    matrices = [spinSystemMatrix[breakpoint:breaks[index + 1], breakpoint:breaks[index + 1]] for index, breakpoint in enumerate(breaks[:-1])]
    # Suppress the printing from qm
    output = sys.stdout
    sys.stdout = open(os.devnull, 'w')
    peaklist = [item for sublist in [qm_spinsystem([ssm[index][index] * frequency for index in range(len(ssm))], ssm) for ssm in matrices] for item in sublist]
    sys.stdout = output
    peaklist_out = [(peak[0] / frequency, peak[1], width, None) for peak in peaklist]
    df_out = pd.DataFrame(peaklist_out, columns=['chemical_shift', 'height', 'width', 'multiplet_id'])
    return df_out

# def peakListFromSpinSystemMatrix(spinSystemMatrix, frequency, width):
#     coords = generateCoordinates(len(spinSystemMatrix))
#     # Suppress the printing from qm
#     output = sys.stdout
#     sys.stdout = open(os.devnull, 'w')
#     combo = secondorder_sparse([spinSystemMatrix[index][index] * frequency for index in range(len(spinSystemMatrix))], spinSystemMatrix)
#     # combo = secondorder_dense([spinSystemMatrix[index][index] * frequency for index in range(len(spinSystemMatrix))], spinSystemMatrix)
#     sys.stdout = output
#     # assigned_peaks = [(peak[0] / frequency, peak[1], width, None) for peak in combo]
#     assigned_peaks = [(combo[0, coord[0], coord[1]] / frequency, combo[1, coord[0], coord[1]], width, coord[-1]) for coord in coords if combo[1, coord[0], coord[1]] >= 0.001]
#     df_out = pd.DataFrame(assigned_peaks, columns=['chemical_shift', 'height', 'width', 'multiplet_id'])
#     return df_out

def generateSublist(ssm, frequency, width):
    coords = generateCoordinates(len(ssm))
    combo = secondorder_sparse([ssm[index][index] * frequency for index in range(len(ssm))], ssm)
    assigned_peaks = [(combo[0, coord[0], coord[1]] / frequency, combo[1, coord[0], coord[1]], width, coord[-1]) for coord in coords if combo[1, coord[0], coord[1]] >= 0.001]
    return assigned_peaks

def generateCoordinates(nspins):
    flatSigma_z = np.array([1, -1])
    flatUnit = np.array([1, 1])
    flatL = np.empty((nspins, 2**nspins), dtype=int)
    for n in range(nspins):
        flatLz_current = 1
        for k in range(nspins):
            if k == n:
                flatLz_current = np.kron(flatLz_current, flatSigma_z)
            else:
                flatLz_current = np.kron(flatLz_current, flatUnit)
        flatL[n] = flatLz_current

    coords = []
    for i in range(len(flatL.transpose())):
        for j in range(len(flatL.transpose()) - i):
            if np.count_nonzero(flatL.transpose()[i] - flatL.transpose()[j + i]) == 1:
                coords.append([i, j + i, nspins - np.where(flatL.transpose()[i] - flatL.transpose()[j + i] != 0)[0][0]])
    return coords

def fullSpinSystemMatrixFromSimplified(couplingGrid, protonCounts, shifts):
    realSsm = []
    for i, row in enumerate(couplingGrid):
        for j in range(protonCounts[i]):
            newrow = []
            for k, value in enumerate(row):
                newrow += [value] * protonCounts[k]
            realSsm.append(newrow)
    ss_matrix = np.array(realSsm, dtype='float')
    ss_matrix = ss_matrix + ss_matrix.T
    RealShifts = []
    for i, shift in enumerate(shifts):
        RealShifts += [shift] * protonCounts[i]
    for i, shift in enumerate(RealShifts):
        ss_matrix[i][i] = shift
    return ss_matrix

# Functions collected from nmrsim
def secondorder_sparse(freqs, couplings, normalize=True, **kwargs):
    """
    Calculates second-order spectral data (frequency and intensity of signals)
    for *n* spin-half nuclei.

    Parameters
    ---------
    freqs : [float...]
        a list of *n* nuclei frequencies in Hz
    couplings : array-like
        an *n, n* array of couplings in Hz. The order
        of nuclei in the list corresponds to the column and row order in the
        matrix, e.g. couplings[0][1] and [1]0] are the J coupling between
        the nuclei of freqs[0] and freqs[1].
    normalize: bool
        True if the intensities should be normalized so that total intensity
        equals the total number of nuclei.

    Returns
    -------
    peaklist : [[float, float]...] numpy 2D array
        of [frequency, intensity] pairs.

    Other Parameters
    ----------------
    cutoff : float
        The intensity cutoff for reporting signals (default is 0.001).
    """
    nspins = len(freqs)
    H = hamiltonian_sparse(freqs, couplings)
    peaklist = solve_hamiltonian(H.todense(), nspins, **kwargs)
    # if normalize:
    #     peaklist = normalize_peaklist(peaklist, nspins)
    return peaklist

def solve_hamiltonian(H, nspins, **kwargs):
    """
    Calculates frequencies and intensities of signals from a spin Hamiltonian
    and number of spins.

    Parameters
    ----------
    H : numpy.ndarray (2D)
        The spin Hamiltonian
    nspins : int
        The number of spins in the system

    Returns
    -------
    [[float, float]...] numpy 2D array of frequency, intensity pairs.

    Other Parameters
    ----------------
    cutoff : float
        The intensity cutoff for reporting signals (default is 0.001).
    """
    I, E = _intensity_and_energy(H, nspins)
    return _compile_peaklist(I, E, **kwargs)

def _intensity_and_energy(H, nspins):
    """
    Calculate intensity matrix and energies (eigenvalues) from Hamiltonian.

    Parameters
    ----------
    H :  numpy.ndarray
        Spin Hamiltonian
    nspins : int
        number of spins in spin system

    Returns
    -------
    (I, E) : (numpy.ndarray, numpy.ndarray) tuple of:
        I : (relative) intensity 2D array
        V : 1-D array of relative energies.
    """
    E, V = np.linalg.eigh(H)
    V = V.real

    # Modification.
    # Reorders the E vector and V matrix to suit the transition matrix.
    # This allows multiplet assignment.
    HF = np.flip(H.diagonal().real)
    permutation = np.argsort(HF)
    idx = np.empty_like(permutation)
    idx[permutation] = np.arange(len(permutation))
    V[:] = V[:, idx]
    E = E[idx]
    # End modification.

    T = _tm_cache(nspins)
    I = np.square(V.T.dot(T.dot(V)))
    return I, E

def _compile_peaklist(I, E, cutoff=0.001):
    """
    Generate a peaklist from intensity and energy matrices.

    Parameters
    ----------
    I : numpy.ndarray (2D)
        matrix of relative intensities
    E : numpy.ndarray (1D)
        array of energies
    cutoff : float, optional
        The intensity cutoff for reporting signals.

    Returns
    -------
    numpy.ndarray (2D)
        A [[frequency, intensity]...] peaklist.
    """
    I_upper = np.triu(I)
    E_matrix = np.abs(E[:, np.newaxis] - E)
    E_upper = np.triu(E_matrix)
    combo = np.stack([E_upper, I_upper])
    return combo
    iv = combo.reshape(2, I.shape[0] ** 2).T
    return iv[iv[:, 1] >= cutoff]
