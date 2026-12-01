pub const NUCLEOTIDE_ALPHABET_UTF8: [u8; 16] = crate::alphabet::NUCLEOTIDE_ALPHABET_UTF8;

#[cfg(test)]
pub mod encoding {
    use crate::alphabet::{
        A_DIGITAL, B_DIGITAL, C_DIGITAL, D_DIGITAL, G_DIGITAL, H_DIGITAL, K_DIGITAL, M_DIGITAL,
        N_DIGITAL, R_DIGITAL, S_DIGITAL, T_DIGITAL, V_DIGITAL, W_DIGITAL, X_DIGITAL, Y_DIGITAL,
    };
    use phf::phf_map;

    pub const UTF8_TO_DIGITAL_NUCLEOTIDE: phf::Map<u8, u8> = phf_map! {
        // core
        b'A' => A_DIGITAL,
        b'a' => A_DIGITAL,

        b'C' => C_DIGITAL,
        b'c' => C_DIGITAL,

        b'G' =>  G_DIGITAL,
        b'g' => G_DIGITAL,

        b'T' =>  T_DIGITAL,
        b't' => T_DIGITAL,
        b'U' =>  T_DIGITAL,
        b'u' => T_DIGITAL,

        // ambiguity
        b'B' => B_DIGITAL,
        b'b' => B_DIGITAL,

        b'D' => D_DIGITAL,
        b'd' => D_DIGITAL,

        b'H' => H_DIGITAL,
        b'h' => H_DIGITAL,

        b'K' =>  K_DIGITAL,
        b'k' => K_DIGITAL,

        b'M' =>  M_DIGITAL,
        b'm' => M_DIGITAL,

        b'N' =>  N_DIGITAL,
        b'n' => N_DIGITAL,

        b'R' =>  R_DIGITAL,
        b'r' => R_DIGITAL,

        b'S' =>  S_DIGITAL,
        b's' => S_DIGITAL,

        b'V' => V_DIGITAL,
        b'v' => V_DIGITAL,

        b'W' =>  W_DIGITAL,
        b'w' => W_DIGITAL,

        b'X' =>  X_DIGITAL,
        b'x' => X_DIGITAL,

        b'Y' =>  Y_DIGITAL,
        b'y' => Y_DIGITAL,
    };
}
