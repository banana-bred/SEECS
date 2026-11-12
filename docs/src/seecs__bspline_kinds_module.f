! BSPLINE-FORTRAN: Multidimensional B-Spline Interpolation of Data on a Regular Grid
!
! Copyright (c) 2015-2023, Jacob Williams
! All rights reserved.
!
! Redistribution and use in source and binary forms, with or without modification,
! are permitted provided that the following conditions are met:
!
! * Redistributions of source code must retain the above copyright notice, this
!   list of conditions and the following disclaimer.
!
! * Redistributions in binary form must reproduce the above copyright notice, this
!   list of conditions and the following disclaimer in the documentation and/or
!   other materials provided with the distribution.
!
! * The names of its contributors may not be used to endorse or promote products
!   derived from this software without specific prior written permission.
!
! THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND
! ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
! WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
! DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR
! ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES
! (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
! LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON
! ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
! (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
! SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
!
! !-----------------------------------------------------------------------------------------
! !
! !  BSPLINE-FORTRAN includes code from CMLIB, a public domain library
! !  from the National Institute of Standards and Technology (NIST)
! !
! !  The CMLIB license is given below:
! !
! !-----------------------------------------------------------------------------------------
!
! The research software provided on this web site ("software") is provided by NIST as a
! public service. You may use, copy and distribute copies of the software in any medium,
! provided that you keep intact this entire notice. You may improve, modify and create
! derivative works of the software or any portion of the software, and you may copy and
! distribute such modifications or works. Modified works should carry a notice stating that
! you changed the software and should note the date and nature of any such change. Please
! explicitly acknowledge the National Institute of Standards and Technology as the source
! of the software.
!
! The software is expressly provided "AS IS." NIST MAKES NO WARRANTY OF ANY KIND, EXPRESS,
! IMPLIED, IN FACT OR ARISING BY OPERATION OF LAW, INCLUDING, WITHOUT LIMITATION, THE
! IMPLIED WARRANTY OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE, NON-INFRINGEMENT
! AND DATA ACCURACY. NIST NEITHER REPRESENTS NOR WARRANTS THAT THE OPERATION OF THE SOFTWARE
! WILL BE UNINTERRUPTED OR ERROR-FREE, OR THAT ANY DEFECTS WILL BE CORRECTED. NIST DOES NOT
! WARRANT OR MAKE ANY REPRESENTATIONS REGARDING THE USE OF THE SOFTWARE OR THE RESULTS
! THEREOF, INCLUDING BUT NOT LIMITED TO THE CORRECTNESS, ACCURACY, RELIABILITY, OR
! USEFULNESS OF THE SOFTWARE.
!
! You are solely responsible for determining the appropriateness of using and distributing
! the software and you assume all risks associated with its use, including but not limited
! to the risks and costs of program errors, compliance with applicable laws, damage to or
! loss of data, programs or equipment, and the unavailability or interruption of operation.
! This software is not intended to be used in any situation where a failure could cause risk
! of injury or damage to property.  The software was developed by NIST employees. NIST
! employee contributions are not subject to copyright protection within the United States.
!
! !-----------------------------------------------------------------------------------------
! ! LAPACK License
! !-----------------------------------------------------------------------------------------
!
! Copyright (c) 1992-2022 The University of Tennessee and The University
!                         of Tennessee Research Foundation.  All rights
!                         reserved.
! Copyright (c) 2000-2022 The University of California Berkeley. All
!                         rights reserved.
! Copyright (c) 2006-2022 The University of Colorado Denver.  All rights
!                         reserved.
!
! $COPYRIGHT$
!
! Additional copyrights may follow
!
! $HEADER$
!
! Redistribution and use in source and binary forms, with or without
! modification, are permitted provided that the following conditions are
! met:
!
! - Redistributions of source code must retain the above copyright
!   notice, this list of conditions and the following disclaimer.
!
! - Redistributions in binary form must reproduce the above copyright
!   notice, this list of conditions and the following disclaimer listed
!   in this license in the documentation and/or other materials
!   provided with the distribution.
!
! - Neither the name of the copyright holders nor the names of its
!   contributors may be used to endorse or promote products derived from
!   this software without specific prior written permission.
!
! The copyright holders provide no reassurances that the source code
! provided does not infringe any patent, copyright, or any other
! intellectual property rights of third parties.  The copyright holders
! disclaim any liability to any recipient for claims brought against
! recipient by any third party for infringement of that parties
! intellectual property rights.
!
! THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
! "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
! LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
! A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
! OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
! SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
! LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
! DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
! THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
! (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
! OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
!
!-----------------------------------------------------------------------------------------
!
!  BSPLINE-FORTRAN includes code from the SLATEC Common Mathematical Library,
!  A public domain work of the U.S. government.
!
!  https://netlib.org/slatec/
!
!-----------------------------------------------------------------------------------------
!*****************************************************************************************
!> author: Jacob Williams
!  license: BSD
!
!### Description
!  Numeric kind definitions for BSpline-Fortran.

    module seecs__bspline_kinds_module

    use,intrinsic :: iso_fortran_env

    implicit none

    private

#ifdef REAL32
    integer,parameter,public :: wp = real32   !! Real working precision [4 bytes]
#elif REAL64
    integer,parameter,public :: wp = real64   !! Real working precision [8 bytes]
#elif REAL128
    integer,parameter,public :: wp = real128  !! Real working precision [16 bytes]
#else
    integer,parameter,public :: wp = real64   !! Real working precision if not specified [8 bytes]
#endif

#ifdef INT8
    integer,parameter,public :: ip = int8     !! Integer working precision [1 byte]
#elif INT16
    integer,parameter,public :: ip = int16    !! Integer working precision [2 bytes]
#elif INT32
    integer,parameter,public :: ip = int32    !! Integer working precision [4 bytes]
#elif INT64
    integer,parameter,public :: ip = int64    !! Integer working precision [8 bytes]
#else
    integer,parameter,public :: ip = int32    !! Integer working precision if not specified [4 bytes]
#endif

!*****************************************************************************************
    end module seecs__bspline_kinds_module
!*****************************************************************************************
