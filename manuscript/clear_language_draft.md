# Fluctuation-Induced Harmonic Selection and Observable-Dependent Attractors in Adaptive Wave-Coupled Oscillator Networks

**Erasmo Calzadilla**

*Working draft — clear-language revision of v1.1.0. Only author-approved passages are incorporated here. The published manuscript and release remain unchanged.*

## Abstract

We use numerical simulations to study a network of oscillators connected by damped elastic strings, whose wave dynamics are described by a small-amplitude linear approximation. Each string adapts its length by comparing how its elastic energy changes with length, with and without a teaching signal.

We find that using the logarithm of the energy instead of the energy itself substantially changes the adaptation process. Mathematical analysis identifies two mechanisms: cancellation of a common length-dependent term and nonlinear rectification of fluctuations in the correlation between oscillators.

These mechanisms favor the spontaneous formation of string lengths near integer multiples of half the excitation wavelength, without explicitly introducing that wavelength into the learning rule.

In the simulations, 91 of 120 networks classified every XOR test case correctly across all evaluation trials. Randomized teaching targets also promoted harmonic organization but failed to solve the task. These results distinguish geometric self-organization of the connections from supervised selection of functional configurations.

## 1. Introduction

Physical learning studies how a system can learn a task by exploiting the physical interactions between its components. Rather than calculating all the necessary adjustments externally, these approaches seek to obtain that information from the behavior of the system itself. One example is coupled learning, developed for elastic and flow networks [1] and demonstrated experimentally with spring networks that learn to produce a desired mechanical response by adjusting their rest lengths [2].
