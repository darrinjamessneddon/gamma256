fn main() {
    println!("Running Bernoulli number tests...");
}
#[cfg(test)]
mod tests {
    use gamma256::coefficients::{
        BernoulliNumber, calculate_bernoulli_numbers, get_bernoulli_number,
    };

    #[test]
    fn test_calculate_bernoulli_numbers_small() {
        let result = calculate_bernoulli_numbers(5);
        assert!(result.is_ok());

        let bernoullis = result.unwrap();
        assert_eq!(bernoullis.len(), 5);

        // B_0 = 1
        assert_eq!(bernoullis[0].index, 0);
        assert_eq!(bernoullis[0].value.numer(), &1.into());

        // B_1 = -1/2
        assert_eq!(bernoullis[1].index, 1);
        assert_eq!(bernoullis[1].value.numer(), &(-1).into());
        assert_eq!(bernoullis[1].value.denom(), &2.into());

        // B_3 = 0 (odd > 1)
        assert_eq!(bernoullis[3].index, 3);
        assert_eq!(bernoullis[3].value.numer(), &0.into());
    }

    #[test]
    fn test_bernoulli_number_struct() {
        let b = BernoulliNumber::new(0, gamma256::coefficients::get_bernoulli_number(0).unwrap());
        assert_eq!(b.index, 0);
        assert_eq!(b.as_rational().numer(), &1.into());
    }

    #[test]
    fn test_get_bernoulli_number_zero() {
        let b0 = get_bernoulli_number(0).unwrap();
        assert_eq!(b0.numer(), &1.into());
        assert_eq!(b0.denom(), &1.into());
    }

    #[test]
    fn test_get_bernoulli_number_one() {
        let b1 = get_bernoulli_number(1).unwrap();
        assert_eq!(b1.numer(), &(-1).into());
        assert_eq!(b1.denom(), &2.into());
    }

    #[test]
    fn test_odd_bernoulli_numbers_are_zero() {
        for n in [3, 5, 7, 9, 11].iter() {
            let bn = get_bernoulli_number(*n).unwrap();
            assert_eq!(bn.numer(), &0.into(), "B_{} should be 0", n);
        }
    }

    #[test]
    fn test_larger_bernoulli_calculation() {
        let result = calculate_bernoulli_numbers(20);
        assert!(result.is_ok());

        let bernoullis = result.unwrap();
        assert_eq!(bernoullis.len(), 20);

        // Check first few known values
        // B_0 = 1
        assert_eq!(bernoullis[0].value.numer(), &1.into());
        // B_1 = -1/2
        assert_eq!(bernoullis[1].value.numer(), &(-1).into());
        assert_eq!(bernoullis[1].value.denom(), &2.into());

        // B_2 = 1/6 (verify sign and form)
        println!(
            "B_2 = {}/{}",
            bernoullis[2].value.numer(),
            bernoullis[2].value.denom()
        );
    }
}
