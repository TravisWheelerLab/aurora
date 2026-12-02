macro_rules! read_le_from_array {
    ($array:ident, &mut $offset:ident, $int_type:ty) => {
        || -> Result<$int_type, crate::formats::bpaf::data::BPAFError> {
            const SIZE: usize = size_of::<$int_type>();
            let end = $offset + SIZE;
            let arr_bytes: [u8; SIZE] = $array
                .get($offset..end)
                .ok_or_else(|| {
                    crate::formats::bpaf::data::BPAFError::InvalidField(
                        $array.len() as u64,
                        end as u64,
                    )
                })
                .map(|v| {
                    v.try_into().map_err(|_e| {
                        crate::formats::bpaf::data::BPAFError::InvalidField(
                            $array.len() as u64,
                            end as u64,
                        )
                    })
                })
                .flatten()?;

            $offset += SIZE;
            Ok(<$int_type>::from_le_bytes(arr_bytes))
        }()
    };
    ($array:ident, $offset:expr, $int_type:ty) => {
        || -> Result<$int_type, crate::formats::bpaf::data::BPAFError> {
            const SIZE: usize = size_of::<$int_type>();
            let end = $offset + SIZE;
            let arr_bytes: [u8; SIZE] = $array
                .get($offset..end)
                .ok_or_else(|| {
                    crate::formats::bpaf::data::BPAFError::InvalidField(
                        $array.len() as u64,
                        end as u64,
                    )
                })
                .map(|v| {
                    v.try_into().map_err(|_e| {
                        crate::formats::bpaf::data::BPAFError::InvalidField(
                            $array.len() as u64,
                            end as u64,
                        )
                    })
                })
                .flatten()?;
            Ok(<$int_type>::from_le_bytes(arr_bytes))
        }()
    };
}

pub(super) use read_le_from_array;

#[cfg(test)]
mod tests {
    use crate::formats::bpaf::data::BPAFError;

    #[test]
    fn test_le_reader() -> Result<(), BPAFError> {
        let le_vals = [1, 0, 0, 0, 0, 8, 0, 0, 0, 0, 2, 0];
        let mut offset = 0;
        let offset_2 = 4;

        assert_eq!(read_le_from_array!(le_vals, &mut offset, u32)?, 1);
        assert_eq!(offset, 4);
        // Not passing &mut should not increment the offset value...
        assert_eq!(read_le_from_array!(le_vals, offset_2, u32)?, 2048);
        assert_eq!(offset_2, 4);

        assert_eq!(read_le_from_array!(le_vals, offset, u32)?, 2048);
        assert_eq!(offset, 4);
        assert_eq!(read_le_from_array!(le_vals, &mut offset, u32)?, 2048);
        assert_eq!(offset, 8);

        assert_eq!(read_le_from_array!(le_vals, &mut offset, u32)?, 131072);

        read_le_from_array!(le_vals, &mut offset, u64).expect_err("Should fail to read value!");

        Ok(())
    }
}
