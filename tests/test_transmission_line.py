import sys
import os
sys.path.append(os.path.join(os.path.join(os.path.dirname(os.path.dirname(__file__)),'src')))
import unittest
import warnings
import numpy as np
from scipy.optimize import brentq
import mpmath
import core
from _constants import e, pi, h, hbar
from utils import TestCaseAppended

# Run plt.ion() to avoid hanging on plt.show() calls
import matplotlib.pyplot as plt
plt.ion()

Z0 = 50.
tau = 100e-12
f0 = 1/(2*tau) # frequency of the fundamental mode of a half-wave resonator

def exact_admittance(w, Z0, tau):
    th = w*tau
    return np.array([
        [-1j/np.tan(th), 1j/np.sin(th)],
        [1j/np.sin(th), -1j/np.tan(th)]])/Z0

class TransmissionLineExpansion(TestCaseAppended):

    def port_admittance(self, circuit, w, n1, n2, ground, **kwargs):
        '''
        Two-port admittance matrix between nodes n1 and n2 (and ground)
        computed from the RLC matrices of the circuit
        '''
        K = np.array(circuit._RLC_matrices['L'](**kwargs), dtype=float)
        C = np.array(circuit._RLC_matrices['C'](**kwargs), dtype=float)
        Y = K/(1j*w) + 1j*w*C
        # The RLC matrices have the row and column of an arbitrary
        # reference node removed: re-insert it (the rows and columns of the full
        # nodal admittance matrix sum to zero) and remove the ground node instead
        g = circuit._RLC_ground_node
        Y = np.insert(Y, g, -np.sum(Y, axis=0), axis=0)
        Y = np.insert(Y, g, -np.sum(Y, axis=1), axis=1)
        Y = np.delete(np.delete(Y, ground, axis=0), ground, axis=1)
        index = lambda n: n if n < ground else n-1
        ports = [index(n1), index(n2)]
        internal = [i for i in range(Y.shape[0]) if i not in ports]
        A = Y[np.ix_(ports,ports)]
        B = Y[np.ix_(ports,internal)]
        D = Y[np.ix_(internal,internal)]
        return A - B@np.linalg.solve(D, B.T)

    def test_admittance_matrix(self):
        tl = core.TL(1, 2, Z0, tau, N=40)
        circuit = core.Network([tl, core.C(1,0,1e-15), core.C(2,0,1e-15)])
        n1, n2 = tl.node_minus, tl.node_plus
        for f in [1e9, 3.3e9, 7e9]:
            w = 2*pi*f
            Y = self.port_admittance(circuit, w, n1, n2, tl.ground)
            # remove the contribution of the capacitors
            Y -= np.diag([1j*w*1e-15]*2)
            Y_exact = exact_admittance(w, Z0, tau)
            self.assertLess(np.amax(np.absolute(Y-Y_exact))/np.amax(np.absolute(Y_exact)), 1e-5)

    def test_static_correction_improves_convergence(self):
        errors = []
        for static_correction in [True, False]:
            circuit = core.Network([core.TL(0, 1, Z0, tau, N=10, static_correction=static_correction)])
            f = circuit.eigenfrequencies()
            errors.append(np.absolute(f[0]-f0/2)/(f0/2))
        self.assertLess(errors[0], 1e-4)
        self.assertLess(errors[0], errors[1]/100)

class ReferenceResonators(TestCaseAppended):

    def test_open_short(self):
        circuit = core.Network([core.TL(0, 1, Z0, tau, N=40)])
        f = circuit.eigenfrequencies()
        expected = (2*np.arange(1,4)-1)*f0/2
        self.assertArrayRelativelyClose(f[:3], expected, digits=4)

    def test_open_open(self):
        circuit = core.Network([core.TL(1, 2, Z0, tau, N=40)])
        f = circuit.eigenfrequencies()
        expected = np.arange(1,4)*f0
        self.assertArrayRelativelyClose(f[:3], expected, digits=4)

    def test_short_short(self):
        # Shorts implemented through small inductors
        Ls = 1e-16
        circuit = core.Network([core.TL(1, 2, Z0, tau, N=10), core.L(1,0,Ls), core.L(2,0,Ls)])
        f = circuit.eigenfrequencies()
        expected = np.arange(1,4)*f0
        self.assertArrayRelativelyClose(f[:3], expected, digits=5)

    def test_short_both_ends_raises(self):
        with self.assertRaises(ValueError):
            core.Network([core.TL(0, 0, Z0, tau, N=10), core.C(0,1,1e-15), core.L(0,1,1e-9)])

    def test_capacitively_loaded(self):
        # grounded at one end, capacitor to ground at the other
        # resonance condition: w C Z0 = cot(w tau)
        circuit = core.Network([core.TL(0, 1, Z0, tau, N=40), core.C(1, 0, 'C')])
        for C in [10e-15, 100e-15, 1e-12]:
            f = circuit.eigenfrequencies(C=C)[0]
            w = brentq(lambda w: w*C*Z0 - 1/np.tan(w*tau), 1e-3/tau, pi/2/tau)
            self.assertRelativelyClose(f, w/2/pi, digits=4)

    def test_labels(self):
        circuit = core.Network([core.TL(0, 1, 'Z', 'tau', N=10), core.C(1, 0, 10e-15)])
        f_label = circuit.eigenfrequencies(Z=Z0, tau=tau)
        f_value = core.Network([core.TL(0, 1, Z0, tau, N=10), core.C(1, 0, 10e-15)]).eigenfrequencies()
        self.assertArrayRelativelyClose(f_label, f_value)
        # Sweep
        f_sweep = circuit.eigenfrequencies(Z=Z0, tau=[tau, 2*tau])
        self.assertArrayRelativelyClose(f_sweep[:,0], f_value)

    def test_GUI_format(self):
        # Format of components created by the GUI
        tl = core.string_to_component('TL', '0,0', '1,0', [Z0, tau, 10], ['Z', None, None])
        self.assertEqual(tl.N, 10)
        self.assertEqual(tl.ground, '__ground')
        self.assertEqual(tl.values, [Z0, tau])
        self.assertEqual(tl.labels, ['Z', None])

class TransmonCoupledToLine(TestCaseAppended):
    '''
    Junction with a shunt capacitor at the open end of a
    quarter-wave resonator (the other end being grounded)
    '''
    Lj = 10e-9
    C = 50e-15

    def admittance(self, w):
        return -1/np.tan(w*tau)/Z0 + w*self.C - 1/(w*self.Lj)

    def admittance_derivative(self, w):
        return tau/np.sin(w*tau)**2/Z0 + self.C + 1/(w**2*self.Lj)

    def test_frequency_and_anharmonicity(self):
        circuit = core.Network([
            core.TL(0, 1, Z0, tau, N=40),
            core.C(1, 0, self.C),
            core.J(1, 0, self.Lj)])
        f, k, A, chi = circuit.f_k_A_chi()
        for m in range(2):
            # the m-th mode is in the (m+1)-th branch of the cotangent
            w = brentq(self.admittance, (m+1e-6)*pi/tau, (m+1-1e-6)*pi/tau)
            self.assertRelativelyClose(f[m], w/2/pi, digits=4)
            # Black-box quantization
            phi_zpf = np.sqrt(hbar/w/self.admittance_derivative(w))/(hbar/2/e)
            Ej = (hbar/2/e)**2/self.Lj/h
            self.assertRelativelyClose(A[m], Ej/2*phi_zpf**4, digits=3)

class LossyLine(TestCaseAppended):

    def test_loss_rate(self):
        # Open-short line loaded by a resistor at its open end
        # Complex resonance: -i cot(w tau)/Z0 + 1/R = 0
        R = 5e3
        circuit = core.Network([core.TL(0, 1, Z0, tau, N=40), core.R(1, 0, R)])
        f, k, A, chi = circuit.f_k_A_chi()
        w = complex(mpmath.findroot(lambda w: -1j*mpmath.cot(w*tau)/Z0 + 1/R, pi/2/tau))
        self.assertRelativelyClose(f[0], np.real(w)/2/pi, digits=4)
        self.assertRelativelyClose(k[0], 2*np.imag(w)/2/pi, digits=3)

class Graphics(TestCaseAppended):

    def test_show(self):
        netlist = os.path.join(os.path.dirname(__file__),'gui_testing_files','transmission_line.txt')
        circuit = core.GUI(netlist, edit=False, plot=False)
        circuit.show(plot=False)
        circuit.show_normal_mode(0, plot=False, C=100e-15)
        self.assertEqual(len(circuit.transmission_lines), 1)
        f = circuit.eigenfrequencies(C=100e-15)
        w = brentq(lambda w: w*100e-15*Z0 - 1/np.tan(w*tau), 1e-3/tau, pi/2/tau)
        self.assertRelativelyClose(f[0], w/2/pi, digits=4)

if __name__ == "__main__":
    unittest.main()
