# Fluctuation-Induced Harmonic Selection and Observable-Dependent Attractors in Adaptive Wave-Coupled Oscillator Networks

**Erasmo Calzadilla**

*Working draft — clear-language revision of v1.1.0. Only author-approved passages are incorporated here. The published manuscript and release remain unchanged.*

## Abstract

We use numerical simulations to study a network of oscillators connected by damped elastic strings, whose wave dynamics are described by a small-amplitude linear approximation. Each string adapts its length by comparing how its elastic energy changes with length, with and without a teaching signal.

We find that using the logarithm of the energy instead of the energy itself substantially changes the adaptation process. Mathematical analysis identifies two mechanisms: cancellation of a common length-dependent term and nonlinear rectification of fluctuations in the correlation between oscillators.

These mechanisms favor the spontaneous formation of string lengths near integer multiples of half the excitation wavelength, without explicitly introducing that wavelength into the learning rule.

In the simulations, 91 of 120 networks classified every XOR test case correctly across all evaluation trials. Randomized teaching targets also promoted harmonic organization but failed to solve the task. These results distinguish geometric self-organization of the connections from supervised selection of functional configurations.

## 1. Introduction

One challenge in physical learning is to make a system learn a task by exploiting the physical interactions between its components, without calculating every adjustment externally. Methods such as coupled learning [1,2] and equilibrium propagation [3–5] provide information for adapting connections from the responses of the system itself. These physical learning methods have also been studied in dissipative systems, nonlinear wave systems, and nonconservative dynamics [6–8].

Wave propagation offers additional possibilities for physical learning because interactions can be modified by tuning the physical properties of the medium through which waves travel [9,10]. Propagation distance can control the sign of coupling between oscillators [12], and wave-mediated interactions can favor wavelength-dependent spatial configurations in optical and acoustic systems [13–15]. Related studies demonstrate optical cavity stabilization by radiation pressure [16] and passive frequency adjustment in mechanical resonators [17]. Adaptive delays have been used to control oscillatory dynamics [18,19], while propagation delays have also been optimized in photonic networks [20]. Fluctuations, in turn, can promote the emergence of ordered states and the synchronization of oscillators [21,22].

Much of the research on physical learning focuses on finding ways to calculate the error gradient. However, the rule used to adapt the connections can also determine which network configurations are stable, independently of their ability to solve a task. Phenomena such as drift and limit cycles observed during physical learning [11] illustrate why these dynamics deserve attention. We seek to understand how different local adaptation rules affect the formation of stable configurations in wave-coupled networks.

In this work, we study a network of isochronous oscillators connected by elastic strings of adjustable length and fixed thickness. Our hypothesis is that the choice of physical observable used to construct the learning rule can determine which string lengths become attractors of the adaptation process. To examine this hypothesis, we compare two local rules based on elastic energy and its logarithm, using mathematical analysis and numerical simulations with correct and randomized teaching targets.

## 2. Physical Model and Adaptation Protocol

### 2.1. Network architecture and wave-mediated coupling

The network consists of 20 isochronous Stuart–Landau oscillators ($n=20$): two input oscillators, one reference oscillator, 16 hidden oscillators ($H=16$), and one output oscillator. Throughout the dynamics, the inputs are forced to take the normalized values $x_1,x_2\in\{-1,+1\}$ (phases $180^\circ$ or $0^\circ$), while the reference is forced to remain at $+1$. The hidden and output oscillators are free to evolve according to their interactions.

Each input oscillator and the reference oscillator is connected to all 16 hidden oscillators, which in turn are connected to the output. An additional connection directly links the reference to the output. The network thus has 65 bidirectional connections ($K=65$).

Each connection consists of an elastic string joining two oscillators. During learning, its length $L_k>0$ can vary continuously, while its thickness and other physical parameters remain fixed.

To calculate wave propagation, we represent each string using 100 uniform segments ($N=100$), each of length $L_k/N$. The model includes string tension, linear mass density, air drag, and internal Kelvin–Voigt damping. The values of these parameters are listed in Table I.
