This README.txt is the only documentation you will need in order to reproduce the explosion of GENEC stellar models using STELLA and all the scientific plotting. 

Unfortunately, not all the stages of this project can be demonsrated due to the proprietary nature of GENEC and STELLA. 
Initially, I wanted to utilize OpenStella since this is the publically avaliable GitHub repository. However, I ran into serious compliation issues that I was not able to resolve, potentially because some files are actualaly missing from the repository. 
Instead, I reached out to Soham Mandal who provided me with a private version of STELLA.

If Prof. Shane wants to spend weeks running a stellar evolution model using GENEC, I'd be happy to share with him all the instructions on how to do that, but if not then he'll have to take my word for the fact that I computed a new model for this project specifically. 
After the model has reached advanced nuclear burning stages GENEC can produce a structure file (P015Z0S0.v0071251). I used this file to create genec.hyd and genec.abn which are required to explode a star in STELLA. Because STELLA is only able to take inputs from MESA I wrote a converter.py. The user can rerun that script to produce those files. Then, I copied over those files into the STELLA folder. 
The computation took a day to run and I had to stop it prematurely due to the deadline of this project. The issues with compilation and runtime are better in STELLA than with GENEC, but it still time consuming and exploits little coding. Therefore, I didn't include STELLA as a part of this repository.

I would like to mention that this project didn't go as anticipated due to the unpredictable nature of the issues that I ran into while computing the model in GENEC and compiling STELLA. I have achieved the coding scope as written in the proposal, but I'm short on the number of models I thought I'd have. Nonetheless, this project has allowed me to set up the perfectly working environment for continunig the stellar evolution beyong the nuclear stages. This will be used in my research and that's what I find the most important goal.

To rerun all the scripts written for this project go to the terminal and run this command:
make

To clear all the outputs run this command:
make clean