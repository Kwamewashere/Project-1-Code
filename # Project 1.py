"""
Project 1: Stochastic simulation of mRNA variability in a single gene: Constant versus switching expression
Author: Kwame Asante
Date Start: 10-12-2026

"""
import numpy as np
import matplotlib
matplotlib.use('tkagg')
import matplotlib.pyplot as plt
import random


# Begin with defining the two genes that will be simulated
G1 = [0]
G2 = [0] 
# Stores the two genes in a temporary variable 'G' as a list

# Defining time as t in a list starting at 0
t = [0]
# time-end set to 1000
tend = 1000
s = [0]

k_1 = 5 # Production rate
gamma_g1 = 0.1 # decay rate

k_2 = 10
gamma_g2 = 0.1

k_on = 0.05
k_off = 0.05

# While loop giving us the last element of the list t
while t[-1] < tend:
    current_G1 = G1[-1]
    current_G2 = G2[-1]
    current_s = s[-1]

    new_S = current_s
    new_G1 = current_G1
    new_G2 = current_G2

    # establishing rates in a list
    rates = [k_on * (1 - current_s), # Promoter on
             k_off * (current_s),    # Promoter off
             k_1, 
             gamma_g1 * current_G1,
             k_2 * current_s, 
             gamma_g2 * current_G2]
    
    rate_sum = sum(rates)

    # scale parameter is 1 over the lambda term for the exponential PDF function
    # using the numpy random (taking the mean) for the exponential distribution
    tau = np.random.exponential(scale = 1/rate_sum)

    # appending the new timepoint with tau, a random timepoint
    t.append(t[-1]+tau)

    # Picking a random decimal between 0 and 1.
    rand = random.uniform(0,1) * rate_sum        


    # G2 On
    if rand < rates[0]:
        new_S = 1
    # G2 Off
    elif rand < sum(rates[:2]):
        new_S = 0
    # G1 Production
    elif rand < sum(rates[:3]):
        new_G1 += 1
    # G1 Decay
    elif rand < sum(rates[:4]):
        new_G1 -= 1
    # G2 Production
    elif rand < sum(rates[:5]):
        new_G2 += 1
    # G2 Decay
    else:
        new_G2 -= 1

    s.append(new_S)
    G1.append(new_G1)
    G2.append(new_G2)

fig, (ax1, ax2) = plt.subplots(2, 1, sharex=True, sharey=False)

line1, = ax1.plot(t,G1, color='b', label="G1") 
line2, = ax2.plot(t,G2, color='r', label="G2")

ax1.set_ylabel('mRNA quantity')
ax2.set_ylabel('mRNA quantity')
ax1.set_xlabel('Time')
ax2.set_xlabel('Time')

ax1.legend(handles=[line1,line2])
plt.show()
