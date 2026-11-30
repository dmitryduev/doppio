KPL/MK

Meta-kernel for VENUS EXPRESS Dataset v101 -- Operational 20231027_001
============================================================================

   This meta-kernel lists the VENUS EXPRESS SPICE kernels that provide
   information for the full mission.

   This set of files and the order in which they are listed were picked to
   provide the best available data and the most complete coverage for the
   specified year based on the information about the kernels available at
   the time this meta-kernel was made. For detailed information about the
   kernels listed below refer to the internal comments included in the
   kernels and the documentation accompanying the VENUS EXPRESS SPICE kernel
   dataset.


Usage of the Meta-kernel
---------------------------------------------------------------------------

   This file is used by the SPICE system as follows: programs that make use
   of this kernel must "load" the kernel normally during program
   initialization. Loading the kernel associates the data items with
   their names in a data structure called the "kernel pool". The SPICELIB
   routine FURNSH loads a kernel into the pool.

   The kernels listed below can be obtained from the ESA SPICE Web server:

      https://spiftp.esac.esa.int/data/SPICE/VENUS-EXPRESS/kernels/

   or from the ESA SPICE FTP server:

      ftp://spiftp.esac.esa.int/data/SPICE/VENUS-EXPRESS/kernels/


Implementation Notes
---------------------------------------------------------------------------

   It is recommended that users make a local copy of this file and
   modify the value of the PATH_VALUES keyword to point to the actual
   location of the VENUS EXPRESS SPICE data set's ``data'' directory
   on their system. Replacing ``/'' with ``\'' and converting line
   terminators to the format native to the user's system may also be
   required if this meta-kernel is to be used on a non-UNIX workstation.


-------------------

   This file was created on October 27, 2023 by xxxxxxx xxxxxxxxx xxxxx ESA/ESAC.
   The original name of this file was VEX_OPS_V101_20231027_001.tm.


   \begindata

     PATH_VALUES       = ( '..' )

     PATH_SYMBOLS      = ( 'KERNELS' )

     KERNELS_TO_LOAD   = (

                           '$KERNELS/ck/ATNV_T6_P051109051109_00570.BC'
                           '$KERNELS/ck/ATNV_MEASURED_2005_V01.BC'
                           '$KERNELS/ck/ATNV_MEASURED_2006_V01.BC'
                           '$KERNELS/ck/ATNV_MEASURED_2007_V01.BC'
                           '$KERNELS/ck/ATNV_MEASURED_2008_V01.BC'
                           '$KERNELS/ck/ATNV_MEASURED_2009_V01.BC'
                           '$KERNELS/ck/ATNV_MEASURED_2010_V01.BC'
                           '$KERNELS/ck/ATNV_MEASURED_2011_V01.BC'
                           '$KERNELS/ck/ATNV_MEASURED_2012_V01.BC'
                           '$KERNELS/ck/ATNV_MEASURED_2013_V01.BC'
                           '$KERNELS/ck/ATNV_MEASURED_2014_V01.BC'
                           '$KERNELS/ck/VEX_ASPERA_SAF_051109_01.BC'
                           '$KERNELS/ck/VEX_BOOM_V01.BC'
                           '$KERNELS/ck/VEX_SA_2006_V0001.BC'
                           '$KERNELS/ck/VEX_SA_2007_V0001.BC'
                           '$KERNELS/ck/VEX_SA_2008_V0033.BC'
                           '$KERNELS/ck/VEX_SA_2009_V0032.BC'
                           '$KERNELS/ck/VEX_SA_2010_V0048.BC'
                           '$KERNELS/ck/VEX_SA_2011_V0052.BC'
                           '$KERNELS/ck/VEX_SA_2012_V0046.BC'
                           '$KERNELS/ck/VEX_SA_2013_V0048.BC'
                           '$KERNELS/ck/VEX_SA_2014_V0044.BC'
                           '$KERNELS/ck/VEX_VIRTIS_2005_V01.BC'
                           '$KERNELS/ck/VEX_VIRTIS_2006_V01.BC'
                           '$KERNELS/ck/VEX_VIRTIS_2007_V01.BC'
                           '$KERNELS/ck/VEX_VIRTIS_2008_V01.BC'
                           '$KERNELS/ck/VEX_VIRTIS_2009_V01.BC'
                           '$KERNELS/ck/VEX_VIRTIS_2010_V01.BC'
                           '$KERNELS/ck/VEX_VIRTIS_2011_V01.BC'
                           '$KERNELS/ck/VEX_VIRTIS_2012_V01.BC'
                           '$KERNELS/ck/VEX_VIRTIS_2013_V01.BC'
                           '$KERNELS/ck/VEX_VIRTIS_2014_V01.BC'

                           '$KERNELS/fk/EARTH_TOPO_050714.TF'
                           '$KERNELS/fk/EARTHFIXEDITRF93.TF'
                           '$KERNELS/fk/ESTRACK_V03.TF'
                           '$KERNELS/fk/RSSD0003.TF'
                           '$KERNELS/fk/VEX_V11.TF'

                           '$KERNELS/ik/VEX_ASPERA4_V03.TI'
                           '$KERNELS/ik/VEX_PFS_V02.TI'
                           '$KERNELS/ik/VEX_SOIR_V02.TI'
                           '$KERNELS/ik/VEX_VIRTIS_V04.TI'
                           '$KERNELS/ik/VEX_VMC_V05.TI'

                           '$KERNELS/lsk/NAIF0011.TLS'

                           '$KERNELS/pck/PCK00010.TPC'
                           '$KERNELS/pck/DE403_MASSES.TPC'

                           '$KERNELS/pck/EARTH_000101_150330_150107.BPC'

                           '$KERNELS/sclk/VEX_141112_STEP.TSC'

                           '$KERNELS/spk/DE405.BSP'
                           '$KERNELS/spk/EARTHSTNS_ITRF93_050714.BSP'
                           '$KERNELS/spk/ESTRACK_V03.BSP'
                           '$KERNELS/spk/ORVM_T19___________00001.BSP'
                           '$KERNELS/spk/VEX_STRUCT_V01.BSP'
                           '$KERNELS/spk/OUTERPLANETS_V0003.BSP'

                         )

   \begintext


SPICE Kernel Dataset Version
--------------------------------------------------------------------------

   The SPICE Kernel Dataset version of the kernels present in this
   meta-kernel is provided by the following keyword (please note that
   this might not be the last version of the SPICE Kernel Dataset):

   \begindata

      SKD_VERSION = 'v101_20231027_001'

   \begintext

   The unique identifier for this meta-kernel is provided by the following
   keyword:

   \begindata

      MK_IDENTIFIER = 'VEX_OPS_V101_20231027_001'

   \begintext


Contact Information
--------------------------------------------------------------------------

   If you have any questions regarding this file contact the
   ESA SPICE Service (ESS) at ESAC:

           xxxxxxx xxxxxxxxx xxxxx
           (+xx) xx-xxxx-xxx
           xxxxx@xxxxxx.xxx.xxx,

   or NAIF at JPL:

           xxxxx xxxxxxx
           +x (xxx) xxx-xxxx
           xxxxx.xxxxxxx@xxx.xxxx.xxx


End of MK file.