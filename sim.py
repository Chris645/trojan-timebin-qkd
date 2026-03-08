from sim_classes import event
from sim_classes import qudit
from sim_classes import cap
from sim_classes import IM
from config import CONVERSION_GAIN, LOSSATINSERTION, REFLECTIONLOSS, OTHERLOSS
import random


def sim(N_bits,troundtrip,Vpi,Vpp,Vbias,A,T,IL,phi,discretization,laser_power,input_bitstr=None,NDim=4):
    
    #Create a random bit string in case the user hasn't inputted one
    if input_bitstr is not None:
        bit_string = input_bitstr
        N_bits = len(input_bitstr)
    else:
        bit_string = [random.randint(0,NDim-1) for i in range(0,N_bits)]
        
    Intensity_Modulator = IM(Vpi,Vpp,Vbias,A,T,IL,bit_string,phi,NDim)
    
    cT = 0;
    c = cap()
    c.addE(event(cT,"Emit Bit",-1,1))
    
    ce = c.nextE()
    cT = ce.get_time()
    kE = ce.get_kind()
    cB = ce.get_qudit()
    c.delE()
    
    bits_dictionary = {}      
    
    Ncb = 0
    
    period = T/NDim #T is the bit period, whilst period is the pulse period
    
    while Ncb<N_bits:
        
        if kE == "Emit Bit":
            # print("-------------------")
            # print("T = ",cT,"  Emit Bit")
            
            c.addE(event(cT + T,"Emit Bit",-1))

            power_inserted = laser_power * 10**(-LOSSATINSERTION/10)
            b = qudit(T,discretization,cT,power_inserted)

            c.addE(event(cT, 'First Enter IM',b))
                
            bits_dictionary[Ncb] = b
            
            Ncb += 1;
            
        elif kE == "First Enter IM":
           # print("-------------------")
           # print("T = ",cT,"  First Enter IM")
           
            Intensity_Modulator.apply_insertionloss(cB)
            Intensity_Modulator.attenuate(cB)
                       
            cB.advance_in_time(troundtrip*period)
           
            # Prioritizes entering the intensity modulator - important when TRoundtrip is an integer multiple of T
            c.addE(event(cT + troundtrip*period, 'Second Enter IM',cB, priority=1))  
            
        elif kE == "Second Enter IM":
            # print("--------------------")
            # print("T = ",cT,"  Second Enter IM")
            
            # Attenuation due to reflection 
            OP_BeforeReflection = cB.get_power()
            OP_AfterReflection = [i*10**(-REFLECTIONLOSS/10) for i in OP_BeforeReflection]
            cB.set_power(OP_AfterReflection)
            
            # Insertion loss of the Intensity Modulator
            Intensity_Modulator.apply_insertionloss(cB)
            
            # Modulation by the Intensity Modulator
            Intensity_Modulator.attenuate(cB)            
            
            c.addE(event(cT,'Detect',cB))
            
        elif kE == "Detect":
            # Amply Conversion from detector into an electrical pulse
            OP_BeforeConversion = cB.get_power()
            OP_AfterOtherLosses = [i*10**(-OTHERLOSS/10) for i in OP_BeforeConversion]
            OP_inVolts = [i*CONVERSION_GAIN for i in OP_AfterOtherLosses]
            cB.set_power(OP_inVolts)
            
        ce = c.nextE()
        cT = ce.get_time()
        kE = ce.get_kind()
        cB = ce.get_qudit()       
        c.delE()
    
    return bit_string, bits_dictionary



          



