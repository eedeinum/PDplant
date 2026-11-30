# PDplant
grid based simulation framework for plant tissues with intracellular transport and intercellular transport via plasmodesmata as well as via influx/efflux over the membrane. Explicit diffusion in both apoplast and cytoplasm. PDEs are solved via FTCS (simple forward scheme) or ADI (alternating direction implicit).  

# Credentials
If using the code, cite Deinum et al. 2025 https://doi.org/10.1101/2025.01.01.631002 (or, once possible, the final published version of the manuscript)
This code is derived from the software used in Deinum et al. 2012 https://doi.org/10.3389/fpls.2012.00096. Key differences are the addition of symplasmic transport and the storage of parameters at the cell level for increased flexibility.

Multiple transported substances can be added in different layers. For example, see https://doi.org/10.1186/s12870-016-0935-9 This is done at the code level. 
