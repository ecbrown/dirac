!
! FILE    : dcbgascip.h
!
!     DEFINITION PARAMETERS GASCIP :
!
!     MAXASH_GASCIP is the limit for the GASCIP CI program
!           (64 bit integers = 64 orbitals)
!     N5 is the max no of reps produced by GMULTSF (and GMULTA)
!
      INTEGER MAXASH_GASCIP, N5
      PARAMETER (MAXASH_GASCIP = 64, N5 = 64)
!
!     /DCI_GASCIP/
!        NREP  : number of symmetries (max 32)
!        IRP   : symmetry number (either boson or fermion)
!        IRRP  : symmetry number
!                (1..NREP is boson, NREP+1..2*NREP is fermion)
!        MK2DEL, ... : MK2 limits
!        MULTB : symmetry multiplication table
!        IRPAMO: symmetry of spinors
!        IEL_STR(i)  : off-set in ISTR for strings with i electrons
!        NEL_STR(I)  : number of strings in ISTR with i electrons
!        NEL_STR_T = sum(nel_str(i), i=0..maxash_gascip)
!        IMK2(:,i), NMK2(:,i): i= 1:A-str, 2:B-str, 3:det
!
!     /DCC_GASCIP/
!        REPNA : string with irrep name for symmetry 1:2*NREP
!
      INTEGER I1_DCI_GASCIP,                                            &
     &     IRRP, IRP, NREP, MULTB,                                      &
     &     MK2DEL, MK2REF, MINMK2, MAXMK2,                              &
     &     IRPAMO, NEL_STR_T, IEL_STR, NEL_STR,                         &
     &     IMK2, NMK2,                                                  &
     &     IPTA2O, IPTB2O, IPTO2A, IPTO2B,                              &
     &     I2_DCI_GASCIP
      COMMON /DCI_GASCIP/ I1_DCI_GASCIP,                                &
     &     IRRP, IRP, NREP, MULTB(N5,0:N5),                             &
     &     MK2DEL, MK2REF, MINMK2, MAXMK2,                              &
     &     IRPAMO(2*MAXASH_GASCIP), NEL_STR_T,                          &
     &     IEL_STR(0:MAXASH_GASCIP), NEL_STR(0:MAXASH_GASCIP),          &
     &     IMK2(-MAXASH_GASCIP:MAXASH_GASCIP,3),                        &
     &     NMK2(-MAXASH_GASCIP:MAXASH_GASCIP,3),                        &
     &     IPTA2O(MAXASH_GASCIP),   IPTB2O(MAXASH_GASCIP),              &
     &     IPTO2A(2*MAXASH_GASCIP), IPTO2B(2*MAXASH_GASCIP),            &
     &     I2_DCI_GASCIP
!
!     IMPORTANT !!!
!     I1_DCI_GASCIP and I2_DCI_GASCIP are tags used to calculate the size of
!     this COMMON block for MPI transfers; they must remain at start/end
!

      CHARACTER*4 REPNA
      COMMON /DCC_GASCIP/ REPNA(N5)
!
! ********************************************************************
!
!     The remaining common block variables are set in the
!     *GASCIP input module and only used when DOGASCIP is true.
!
!     /DC_GASCIP_ORB/
!
      INTEGER IGASCIP_NISH,IGASCIP_NASH,                                &
     &     IGASCIP_NASHT,IGASCIP_REP,IGASCIP_STATE,                     &
     &     IGASCIP_NGAS,IGASCIP_NAELEC,                                 &
     &     IGASCIP_MK2REF,IGASCIP_MK2DEL,IGASCIP_MINMK2, IGASCIP_MAXMK2,&
     &     IGASCIP_NGSH,IGASCIP_NGASSP
      LOGICAL GASCIP_UCIBOS
      COMMON /DC_GASCIP_ORB/ IGASCIP_NISH(2),IGASCIP_NASH(2),           &
     &     IGASCIP_NASHT,IGASCIP_REP,IGASCIP_STATE,                     &
     &     IGASCIP_NGAS,IGASCIP_NAELEC,                                 &
     &     IGASCIP_MK2REF,IGASCIP_MK2DEL,IGASCIP_MINMK2, IGASCIP_MAXMK2,&
     &     IGASCIP_NGSH(2,MAXASH_GASCIP),IGASCIP_NGASSP(2,MAXASH_GASCIP)&
     &    ,GASCIP_UCIBOS
! --- end of dcbgascip.h ---
