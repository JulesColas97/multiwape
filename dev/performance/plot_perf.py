import matplotlib.pyplot as plt


# Lx = 800; Lz = 200; no flow, no terrain, Multidomai
# save side and receiver
freq = [50, 100, 200, 400, 800, 1000, 1500, 2000]
t = [0.711, 0.78, 0.90, 2.935, 11.998, 19.725, 51.194, 89.6 ]
mem_kb = [29, 29, 30, 38, 62, 78, 131, 201 ]
plt.figure(1)
plt.subplot(121)
plt.plot(freq,t)
plt.subplot(122)
plt.plot(freq,mem_kb)


# Lx = 800; Lz = 200; With Flow and Terrain interpo Multidomain
# save side and receiver
freq = [50, 100, 200, 400, 800, 1000, 1500, 2000]
t = [3.7, 3.7, 4.0, 7.113, 20.116, 30.292, 76.54, 144]
mem_kb = [98, 98, 98, 129, 246, 329, 612, 999]
plt.figure(1)
plt.subplot(121)
plt.plot(freq,t,'+--', color='tab:blue')
plt.subplot(122)
plt.plot(freq,mem_kb,'+--', color='tab:blue')


# Lx = 800; Lz = 200; no flow, no terrain, GTPE
# save side and receiver
freq = [50, 100, 200, 400, 800, 1000, 1500, 2000]
t = [0.9, 0.892, 1.28, 5.09, 20.89, 33.856, 78.7, 118]
mem_kb = [162, 161, 191, 545, 1782, 2666, 5646, 9726]
plt.subplot(121)
plt.plot(freq,t)
plt.subplot(122)
plt.plot(freq,mem_kb)


# Lx = 800; Lz = 200; With flow, with terrain, GTPE
# save side and receiver
freq = [50, 100, 200, 400, 800, 1000, 1500, 2000]
t = [3.8, 3.9, 4.1, 7.7, 22.7, 33.5, 75.3, 137.5]
mem_kb = [218, 218, 248,614, 1868, 2761,5762, 9863]
plt.subplot(121)
plt.plot(freq,t,'+--', color='tab:orange')
plt.subplot(122)
plt.plot(freq,mem_kb,'+--', color='tab:orange')


plt.subplot(121)
plt.xlabel("frequencies (Hz)")
plt.ylabel("TCPU (s)")
plt.legend(["multi", "multi,  flow+terrain", 
            "gtpe", "gtpe, flow+terrain"])



plt.subplot(122)
plt.xlabel("frequencies (Hz)")
plt.ylabel("max RSS (MB)")
plt.tight_layout()


# influence of prop distance
# -----------------------------------------------------------------------------
# f = 1000; Lz = 200; with flow, with terrain, GTPE
# save side and receiver
R = [50, 100, 200, 300,400, 500,600,800]
t = [4.4, 5.9, 9.4, 12.9, 15.2, 18.4, 21.6, 27.0]
mem_kb = [227, 395, 734, 1072, 1410, 1748, 2086, 2761]

plt.figure()
plt.subplot(121)
plt.plot(R,t,'+--', color='tab:orange')
plt.xlabel("R (m)")
plt.ylabel("TCPU (s)")
plt.subplot(122)
plt.plot(R,mem_kb,'+--', color='tab:orange')
plt.xlabel("R (m)")
plt.ylabel("RSS (MB)")


# f = 1000; Lz = 200; with flow, with Terrain, Multi
# save side and receiver
R = [50, 100, 200, 300,400, 500,600,800]
t = [4.4, 5.5, 12.1, 18.5, 21.1, 22.8, 26.5,31.0]
mem_kb = [100, 102, 301, 305, 309, 313, 317, 325]

plt.subplot(121)
plt.plot(R,t,'+--', color='tab:blue')
plt.xlabel("Lz (m)")
plt.ylabel("TCPU (s)")
plt.subplot(122)
plt.plot(R,mem_kb,'+--', color='tab:blue')
plt.xlabel("Lz (m)")
plt.ylabel("RSS (MB)")
plt.legend(["multi", "gtpe"])
plt.tight_layout()

# influence of domain height
# -----------------------------------------------------------------------------

# f = 1000; Lx = 800; with flow, with Terrain, GTPE
# save side and receiver
Lz = [50, 75, 100, 125, 150, 200, 250, 300]
t = [8.5, 11.9, 14.8, 17.9, 20.6, 27.9,34.99, 42.143 ]
mem_kb = [752, 1087, 1422, 1757, 2091, 2761, 3430, 4099]

plt.figure()
plt.subplot(121)
plt.plot(Lz,t,'+--', color='tab:orange')
plt.xlabel("Lz (m)")
plt.ylabel("TCPU (s)")
plt.subplot(122)
plt.plot(Lz,mem_kb,'+--', color='tab:orange')
plt.xlabel("Lz (m)")
plt.ylabel("RSS (MB)")
plt.legend(["gtpe", "multi"])
plt.tight_layout()



# f = 1000; Lx = 800; with flow, with Terrain, Multi
# save side and receiver
Lz = [50, 75, 100, 125, 150, 200, 250, 300]
t = [7.0, 10.3, 13.7, 17.6, 23.4, 29.8, 44.8, 58.6]
mem_kb = [91, 114, 142, 176, 218, 325, 463, 629]

plt.subplot(121)
plt.plot(Lz,t,'+--', color='tab:blue')
plt.xlabel("Lz (m)")
plt.ylabel("TCPU (s)")
plt.subplot(122)
plt.plot(Lz,mem_kb,'+--', color='tab:blue')
plt.xlabel("Lz (m)")
plt.ylabel("RSS (MB)")
plt.legend(["gtpe", "multi"])
plt.tight_layout()


plt.show()

